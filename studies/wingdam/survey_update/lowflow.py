"""Check September hydraulic plausibility at the 1995 field card without fitting a stage."""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import shapely as shp
from water_fields import CACHE, HERE, OUT, STUDY

sys.path.insert(0, str(STUDY))
from hydro2d.coupling import Corridor
from hydro2d.run import run
from hydro2d.wet_widths import transects

from goldflow.cycles import load_experiment

SOURCE = CACHE / "september"
TARGET = OUT / "september"
SURFACES = ("area", "point", "relief")


def terrain(sampling):
    folder = CACHE / "relief" if sampling == "relief" else CACHE
    with np.load(folder / "mesh.npz") as f:
        mesh = dict(f)
    if sampling == "point":
        mesh["z"] = mesh["z_point"]
    return mesh


def september():
    data = pd.read_csv(STUDY / "derived/daily.csv", keep_default_na=False)
    month = data[data.date.str.startswith("1938-09-")]
    np.testing.assert_array_equal(
        month.date, pd.date_range("1938-09-01", periods=30).strftime("%Y-%m-%d")
    )
    np.testing.assert_array_equal(month.station, "08KE004")
    unflagged = month[month.flag == ""]
    assert len(unflagged) == 23 and (month.flag != "").sum() == 7
    # The September 1938 range is seasonal context only. Repeat the median after
    # dropping the estimated daily means, without using them to fill the gap.
    qs = np.r_[month.q_m3_s.quantile([0.5, 0, 1]).to_numpy(), unflagged.q_m3_s.median()]
    np.testing.assert_array_equal(qs, [0.510, 0.379, 0.609, 0.464])
    return month, qs


def solve(threads, extend=False, only=None):
    _, qs = september()
    exp = load_experiment(STUDY / "cycles.yaml")
    SOURCE.mkdir(exist_ok=True, parents=True)
    for q in qs:
        for sampling in SURFACES if only is None else [only]:
            mesh = terrain(sampling)
            target = SOURCE / f"{sampling}_{q:.3f}"
            if extend:
                if not Path(str(target) + ".csv").exists():
                    continue
                if converged(pd.read_csv(str(target) + ".csv"), q):
                    continue
                target = SOURCE / (target.name + "_long")
            print("Starting", target.name, flush=True)
            path = Path(str(target) + ".npz")
            if path.exists() and Path(str(target) + ".csv").exists():
                with np.load(path) as a:
                    np.testing.assert_allclose(a["z"], mesh["z"], rtol=0, atol=1e-9)
                    np.testing.assert_equal(float(a["q"]), q)
                continue
            run(
                mesh,
                exp,
                float(q),
                0,
                "DE1",
                threads,
                21600 if extend else 10800,
                120,
                target,
                check=True,
            )


def converged(log, q):
    if len(log) < 3 or log.t_s.iloc[-1] < 2040 or not (log.q_m3_s == q).all():
        raise ValueError("Short or mismatched hydraulic run")
    if log.error_m3.abs().max() > log.source_m3.iloc[-1] * 1e-7:
        raise ArithmeticError("Water balance failed")
    np.testing.assert_allclose(log.source_m3, log.t_s * q, rtol=1e-8, atol=1e-9)
    return bool(
        (log.tail(3).outflow_m3_s / q - 1).abs().max() < 0.005
        and log.tail(3).l1_volume_fraction.max() < 0.01
    )


def sections(mesh, local, wet, depth):
    """All connected channel intervals within ±45 m, no corridor-wide depth averaging."""
    table, _, _, lines = transects()
    triangles = shp.polygons((mesh["xy"] + mesh["origin"])[mesh["cells"]])
    ids = np.flatnonzero(wet)
    i, k = shp.STRtree(triangles[ids]).query(lines[local], predicate="intersects")
    parts = shp.intersection(lines[local][i], triangles[ids[k]])
    lengths = shp.length(parts)
    out = []
    for j, num in enumerate(np.flatnonzero(local)):
        keep = (i == j) & (lengths > 1e-7)
        width = shp.length(shp.union_all(parts[keep]))
        values = depth[ids[k[keep]]]
        out.append(
            (
                num,
                table.station_m.iloc[num],
                width,
                values.max() if len(values) else np.nan,
                np.average(values, weights=lengths[keep]) if len(values) else np.nan,
            )
        )
    return pd.DataFrame(
        out, columns=["transect", "station_m", "total_wet_width_m", "max_depth_m", "mean_depth_m"]
    )


def export():
    TARGET.mkdir(exist_ok=True, parents=True)
    month, qs = september()
    month.to_csv(TARGET / "gauge.csv", index=False)
    table, *_ = transects()
    pos = pd.read_csv(HERE / "gravel/placements.csv").query("site == 5")
    station = pos.set_index("placement").station_m
    # Report a single transect and a neighbourhood of ±1 and ±3 channel widths.
    width = pd.read_csv(HERE / "gravel/cards.csv").query("site == 5").channel_width_m.item()
    local = (
        (table.station_m <= 750)
        | (table.station_m.between(1008.44, 1152.51))
        | (table.station_m.between(2449.07, 2593.14))
    )
    with np.load(CACHE / "mesh.npz") as f:
        mesh = dict(f)
    corridor = Corridor(mesh)
    rows = []
    summaries = []
    states = {}
    logs = []
    checks = []
    for q in qs:
        for sampling in SURFACES:
            stem = SOURCE / f"{sampling}_{q:.3f}"
            for suffix in ["", "_long"]:
                path = str(stem) + suffix
                log = pd.read_csv(path + ".csv").drop(columns="wall_s")
                use = converged(log, q)
                out_error = (log.tail(3).outflow_m3_s / q - 1).abs().max()
                checks.append(
                    {
                        "sampling": sampling,
                        "q_m3_s": q,
                        "extended": bool(suffix),
                        "used": use,
                        "final_s": log.t_s.iloc[-1],
                        "max_error_pct": 100 * out_error,
                        "max_volume_change": log.tail(3).l1_volume_fraction.max(),
                        "max_residual_m3": log.error_m3.abs().max(),
                    }
                )
                logs.append(log.assign(sampling=sampling, extended=bool(suffix), used=use))
                if use:
                    break
            if not use:
                print("Excluded nonstationary control", stem.name)
                continue
            with np.load(path + ".npz") as data:
                np.testing.assert_allclose(data["z"], terrain(sampling)["z"], rtol=0, atol=1e-9)
                if (
                    data["mesh"] != corridor.digest
                    or data["q"] != q
                    or not np.isfinite(data["h"]).all()
                ):
                    raise ValueError("Wrong September state")
                depth = data["h"]
            wet = corridor.connected(depth)
            states[stem.name] = depth
            cuts = sections(mesh, local.to_numpy(), wet, depth).assign(sampling=sampling, q_m3_s=q)
            rows.append(cuts)
            for name, s in station.items():
                for factor in [0, 1, 3]:
                    distance = (cuts.station_m - s).abs()
                    within = (
                        cuts[distance == distance.min()]
                        if not factor
                        else cuts[distance <= factor * width]
                    )
                    summaries.append(
                        {
                            "sampling": sampling,
                            "q_m3_s": q,
                            "location": name,
                            "centre_m": s,
                            "half_window_m": factor * width,
                            "transects": len(within),
                            "wet_width_mean_m": within.total_wet_width_m.mean(),
                            "max_depth_low_m": within.max_depth_m.min(),
                            "max_depth_high_m": within.max_depth_m.max(),
                            "max_depth_mean_m": within.max_depth_m.mean(),
                            "max_outlet_mismatch_pct": 100 * out_error,
                        }
                    )
    pd.concat(logs).to_csv(TARGET / "balance.csv", index=False)
    pd.DataFrame(checks).to_csv(TARGET / "convergence.csv", index=False)
    pd.concat(rows).to_csv(TARGET / "sections.csv", index=False)
    np.savez_compressed(TARGET / "depths_m.npz", **states)
    df = pd.DataFrame(summaries)
    df.to_csv(TARGET / "field_comparison.csv", index=False)
    print(df.query("location == 'card' and half_window_m == 45").round(4).to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("command", choices=("solve", "extend", "export"))
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--only", choices=SURFACES)
    args = p.parse_args()
    if args.command in {"solve", "extend"}:
        solve(args.threads, args.command == "extend", args.only)
    else:
        export()
