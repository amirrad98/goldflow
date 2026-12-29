"""Independent mass, distance, event and sensitivity calculations for the Wingdam study."""

from __future__ import annotations

import argparse
import json
import os
import time
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
from channel import network as geometry
from lidar import DERIVED, ROOT
from shapely.geometry import LineString, Point, shape

from goldflow.core.config import load_config
from goldflow.core.models import State
from goldflow.hydrology import solve
from goldflow.particles import simulate
from goldflow.terrain import load_dem, read_network

OUT = ROOT.parents[1] / "outputs" / "wingdam_lightning"
CFG = load_config(ROOT / "wingdam.yaml")


def build():
    grid = load_dem(DERIVED / "elevation.tif")
    return read_network(DERIVED / "network.csv", grid)


def balance(p):
    state = np.asarray(p.state)
    distance = np.asarray(p.distance_m)
    stopped = np.isin(state, [State.DEPOSITED, State.TRAPPED])
    active = np.isin(state, [State.SUSPENDED, State.BEDLOAD])
    exited = state == State.EXITED
    mobile_rest = stopped & (distance > 0)
    stayed = stopped & (distance == 0)
    m = np.asarray(p.mass_kg)
    assert np.all((stopped.astype(int) + active + exited) == 1)
    np.testing.assert_array_equal(
        np.asarray(p.depositions) - np.asarray(p.remobilizations), stopped.astype(int)
    )
    np.testing.assert_allclose(m.sum(), 1.0, atol=1e-13, rtol=0)
    mass = lambda mask: m[mask].sum() / m.sum()
    return {
        "never_moved": mass(stayed),
        "rest_after_motion": mass(mobile_rest),
        "in_motion": mass(active),
        "exited": mass(exited),
        "mean_distance_m": distance.mean(),
        "events": np.sum(p.depositions),
        "restarts": np.sum(p.remobilizations),
    }


def link_inputs():
    """Replace local absolute paths with relocatable links in this study's exports."""
    config = OUT / "config.json"
    if load_config(config) != CFG:
        raise ValueError("Expected an export of the supplied wingdam.yaml configuration")
    provenance = {
        "elevation": ("observed terrain product", "1 m GeoBC ground elevation mosaic, CGVD2013"),
        "network": (
            "estimated",
            "Atlas-constrained least-cost path, smoothed profile and width proxies",
        ),
        "geology": ("mapped interpretation", "BCGS polygons clipped to DEM extent"),
        "boreholes": (
            "interpreted from recorded logs",
            "Surface and underground intervals. No grade field used.",
        ),
        "geophysics": (
            "digitized approximation",
            "ARIS 32493 normalized plot sampled near GPS sites",
        ),
    }
    cfg = json.loads(config.read_text())
    cat = json.loads((OUT / "catalogue.json").read_text())
    for key, (kind, note) in provenance.items():
        file = getattr(CFG.data, key).local_file
        relative = Path(os.path.relpath(file, OUT)).as_posix()
        cfg["data"][key]["local_file"] = relative
        record = cat["datasets"][key]
        record.update(source=relative, provenance=kind)
        if note not in record["history"]:
            record["history"].append(note)
    cat["datasets"]["boreholes"]["units"] = "m, degrees"
    cat["datasets"]["discharge"] = {
        "source": Path(os.path.relpath(DERIVED / "daily.csv", OUT)).as_posix(),
        "licence": "Environment and Climate Change Canada, Open Government Licence – Canada",
        "units": "m³/s",
        "resolution_m": None,
        "provenance": "archived daily means, some estimated",
        "history": [
            "Station 08KE004, 337 reported days, 1938–40",
            "Pooled empirical percentiles and maximum as steady flows",
        ],
    }
    cat["source_manifest"] = Path(os.path.relpath(ROOT / "sources.json", OUT)).as_posix()
    for path, data in [(config, cfg), (OUT / "catalogue.json", cat)]:
        path.write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + chr(10))
    assert load_config(config) == CFG


def summarize():
    link_inputs()
    net = build()
    dist = np.r_[0, net.length_m.cumsum()]
    line = LineString(np.vstack((net.start, net.end[-1])))
    info = json.loads((DERIVED / "gauge.json").read_text())
    pt = Point(info["x"], info["y"])
    print("Gauge offset", line.distance(pt), "at station", line.project(pt))
    layers = json.loads((DERIVED / "geology.json").read_text())["features"]
    for row in layers:
        print(
            row["properties"]["GEOLOGY_UNIT_CODE"],
            round(line.intersection(shape(row["geometry"])).length, 1),
        )
    rows = []
    spatial = []
    size = []
    for row in pd.read_csv(OUT / "summary.csv").itertuples():
        case = OUT / "scenarios" / row.scenario
        p = pd.read_csv(case / "particles.csv")
        f = pd.read_csv(case / "hydraulics.csv")
        a = pd.read_csv(case / "accumulation.csv")
        b = balance(p)
        m = net.width_m * f.depth_m * f.velocity_m_s
        np.testing.assert_allclose(m, row.discharge_m3_s, rtol=1e-12)
        np.testing.assert_allclose(p.distance_m, dist[p.reach] + p.offset_m, rtol=1e-10, atol=1e-8)
        assert p.motion_s.between(0, 3600.000001).all()
        np.testing.assert_allclose(
            row.resting_kg, b["never_moved"] + b["rest_after_motion"], atol=1e-12
        )
        np.testing.assert_allclose(row.exited_kg, b["exited"], atol=1e-12)
        for mm, group in p.groupby("diameter_m"):
            q = group.mass_kg.sum()
            size.append(
                {
                    "scenario": row.scenario,
                    "mm": mm * 1000,
                    "mean_m": group.distance_m.mean(),
                    "rest_after_motion": group.loc[
                        (group.distance_m > 0) & group.state.isin([3, 4]), "mass_kg"
                    ].sum()
                    / q,
                    "never_moved": group.loc[group.distance_m == 0, "mass_kg"].sum() / q,
                    "exited": group.loc[group.state == 5, "mass_kg"].sum() / q,
                }
            )
        with np.load(case / "trajectories.npz", allow_pickle=False) as t:
            assert (
                np.isfinite(t["xy"]).all()
                and np.diff(t["times_s"]).min() > 0
                and t["times_s"][-1] == 3600
                and t["xy"].shape == (241, 5000, 2)
            )
            np.testing.assert_allclose(t["xy"][-1], p[["x", "y"]], rtol=0, atol=1e-7)
            np.testing.assert_array_equal(t["states"][-1], p.state)
            assert np.all(np.diff((t["states"] == State.EXITED).astype(int), axis=0) >= 0)
            assert (t["states"][0] == 0).all()
        for name, field in [
            ("depth", f.depth_m),
            ("speed", f.velocity_m_s),
            ("shear", f.shear_pa),
            ("Froude", f.velocity_m_s / np.sqrt(9.81 * f.depth_m)),
        ]:
            b.update(
                {
                    name + "_min": field.min(),
                    name + "_median": field.median(),
                    name + "_max": field.max(),
                }
            )
        rows.append(dict(scenario=row.scenario, q=row.discharge_m3_s, **b))
        moved = (p.distance_m > 0) & p.state.isin([3, 4])
        counts = np.bincount(p.reach[moved], minlength=len(net.start))
        mass = np.bincount(p.reach[moved], weights=p.mass_kg[moved], minlength=len(net.start))
        np.testing.assert_allclose(mass.sum(), b["rest_after_motion"], rtol=1e-12)
        spatial.append(
            pd.DataFrame(
                {
                    "scenario": row.scenario,
                    "reach": f.reach,
                    "from_m": dist[:-1],
                    "to_m": dist[1:],
                    "x": a.x,
                    "y": a.y,
                    "rest_after_motion_kg": mass,
                    "after_motion_count": counts,
                    "after_motion_g_per_m": 1000 * mass / net.length_m,
                    "never_moved_kg": (a.mass_kg - mass).clip(lower=0),
                    "deposition_events": a.depositions,
                    "remobilization_events": a.remobilizations,
                    "depth_m": f.depth_m,
                    "velocity_m_s": f.velocity_m_s,
                    "shear_pa": f.shear_pa,
                }
            )
        )
    df = pd.DataFrame(rows)
    print(df.iloc[:, :9].round(5).to_string(index=False))
    df.to_csv(OUT / "transport_budget.csv", index=False)
    pd.concat(spatial).to_csv(OUT / "by_reach.csv", index=False)
    pd.DataFrame(size).to_csv(OUT / "by_diameter.csv", index=False)


def sensitivity():
    net = build()
    sections = pd.read_csv(DERIVED / "cross_sections.csv")
    flow = pd.read_csv(DERIVED / "flows.csv").set_index("scenario")
    p, s = CFG.particles, CFG.simulation
    # All cases reuse the same 8 seeds. A time step change alters the random draws.
    scenarios = {
        "baseline": (net, p, s),
        "n035": (replace(net, manning_n=np.full_like(net.slope, 0.035)), p, s),
        "n055": (replace(net, manning_n=np.full_like(net.slope, 0.055)), p, s),
        "narrow": (replace(net, width_m=geometry(sections, 0.2).width_m.to_numpy()), p, s),
        "wide": (replace(net, width_m=geometry(sections, 0.75).width_m.to_numpy()), p, s),
        "smooth60": (replace(net, slope=geometry(sections, sigma_m=60).slope.to_numpy()), p, s),
        "traps05": (replace(net, trap=np.full_like(net.slope, 0.05)), p, s),
        "sources": (net, p.model_copy(update={"source_reaches": list(range(20))}), s),
        "unflagged": (net, p, s),
        "dt1": (net, p, s.model_copy(update={"timestep_seconds": 1})),
    }
    rows = []
    histograms = []
    start = time.monotonic()
    for key, (channel, particles, settings) in scenarios.items():
        for label in CFG.hydrology.scenarios:
            q = flow.loc[label, "unflagged_m3_s" if key == "unflagged" else "all_m3_s"]
            field = solve(channel, q)
            for seed in range(CFG.project.random_seed, CFG.project.random_seed + 8):
                r = simulate(
                    channel, field, particles, settings.model_copy(update={"frames": 2}), seed
                )
                assert abs(r.diagnostics["mass_error_kg"]) < 1e-12
                p_end = r.particles
                stopped = np.isin(p_end.state, [State.DEPOSITED, State.TRAPPED]) & (
                    p_end.distance_m > 0
                )
                complete = np.bincount(p_end.reach[stopped], minlength=len(channel.length_m))
                histograms.append(complete)
                rows.append(dict(test=key, scenario=label, q=q, seed=seed, **balance(r.particles)))
        print(key, len(rows), "runs", round(time.monotonic() - start, 1), "s", flush=True)
        pd.DataFrame(rows).to_csv(OUT / "sensitivity.csv", index=False)
    data = pd.DataFrame(rows)
    counts = np.asarray(histograms, dtype="int32")
    np.testing.assert_allclose(counts.sum(axis=1) / p.count, data.rest_after_motion, atol=1.0e-12)
    pd.concat(
        [
            data[["test", "scenario", "seed"]],
            pd.DataFrame(counts, columns=[f"reach_{i}" for i in range(counts.shape[1])]),
        ],
        axis=1,
    ).to_csv(OUT / "sensitivity_reaches.csv", index=False)
    summary = data.groupby(["test", "scenario"], sort=False)[
        ["never_moved", "rest_after_motion", "in_motion", "exited", "mean_distance_m"]
    ].agg(["mean", "min", "max", "std"])
    summary.columns = ["_".join(c) for c in summary.columns]
    summary.reset_index().to_csv(OUT / "sensitivity_summary.csv", index=False)
    # Compare exactly with the independently loaded full-output summary.
    original = pd.read_csv(OUT / "transport_budget.csv")
    for col in ["never_moved", "rest_after_motion", "in_motion", "exited", "mean_distance_m"]:
        np.testing.assert_allclose(
            data.query("test=='baseline' and seed==42026")[col], original[col], atol=1e-12
        )
    print("Budget, timestep and seed checks passed.", flush=True)


def horizon():
    """Continue identical baseline pulses to test whether a one-hour patch survives."""
    net = build()
    rows = []
    for label in CFG.hydrology.scenarios:
        q = CFG.hydrology.discharge_m3_s[label]
        hydraulic = solve(net, q)
        # Event-based dynamics do not depend on the output frame schedule.
        extended = CFG.simulation.model_copy(update={"duration_seconds": 14400, "frames": 97})
        for seed in range(CFG.project.random_seed, CFG.project.random_seed + 8):
            r = simulate(net, hydraulic, CFG.particles, extended, seed)
            assert abs(r.diagnostics["mass_error_kg"]) < 1.0e-12
            stopped = np.isin(r.states, [State.DEPOSITED, State.TRAPPED])
            travelled = np.any(r.xy != net.start[0], axis=2)
            at_hour = np.flatnonzero(r.times_s == 3600).item()
            if seed == CFG.project.random_seed:
                with np.load(
                    OUT / "scenarios" / label / "trajectories.npz", allow_pickle=False
                ) as run:
                    for key, values in [("xy", r.xy), ("states", r.states)]:
                        np.testing.assert_array_equal(run[key][-1], values[at_hour])
            n = CFG.particles.count
            resting = stopped & travelled
            was_resting = resting[at_hour]
            df = pd.DataFrame(
                {
                    "scenario": label,
                    "q": q,
                    "seed": seed,
                    "t_seconds": r.times_s,
                    "unreleased": (r.states == State.UNRELEASED).sum(axis=1) / n,
                    "never_moved": (stopped & ~travelled).sum(axis=1) / n,
                    "rest_after_motion": resting.sum(axis=1) / n,
                    "in_motion": np.isin(r.states, [State.SUSPENDED, State.BEDLOAD]).sum(axis=1)
                    / n,
                    "exited": (r.states == State.EXITED).sum(axis=1) / n,
                    "hour1_rested_count": was_resting.sum(),
                    "hour1_rested_now_exited": (r.states[:, was_resting] == State.EXITED).sum(
                        axis=1
                    ),
                }
            )
            df.loc[df.t_seconds < 3600, "hour1_rested_now_exited"] = np.nan
            np.testing.assert_allclose(df.iloc[:, 4:9].sum(axis=1), 1, atol=1.0e-12)
            assert df.exited.is_monotonic_increasing
            rows.append(df)
        print("Extended", label, flush=True)
    table = pd.concat(rows, ignore_index=True)
    baseline = pd.read_csv(OUT / "sensitivity.csv").query('test=="baseline"')
    cols = ["never_moved", "rest_after_motion", "in_motion", "exited"]
    np.testing.assert_allclose(
        table.loc[table.t_seconds == 3600, cols], baseline[cols], atol=1.0e-12
    )
    table.to_csv(OUT / "retention_through_time.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--sensitivity", action="store_true")
    parser.add_argument("--output", type=Path, default=OUT, help="GoldFlow result directory")
    args = parser.parse_args()
    OUT = args.output.resolve()
    summarize()
    if args.sensitivity:
        sensitivity()
        horizon()
