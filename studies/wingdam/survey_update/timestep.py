"""Numerical controls only. Halve the DE1 Courant number without changing acceptance rules."""

import argparse

import numpy as np
import pandas as pd
from lowflow import converged, terrain
from water_fields import CACHE, HERE, OUT, run

from goldflow.cycles import load_experiment
from goldflow.hydrology.unstructured import bottom_stress

CONTROLS = {"old": ("point", 0.379), "section": ("relief", 0.464), "crest": ("area", 49.3)}
FOLDER = CACHE / "courant"


def calculate(tag):
    FOLDER.mkdir(exist_ok=True, parents=True)
    bed, q = CONTROLS[tag]
    exp = load_experiment(HERE / "replay.yaml")
    run(terrain(bed), exp, q, 0, "DE1", 1, 10800, 120, FOLDER / tag, check=True, cfl=0.5)


def check():
    from hydro2d.coupling import Corridor

    dest = OUT / "flow/courant"
    dest.mkdir(exist_ok=True)
    rec = []
    rows = []
    events = []
    archive = {}
    exp = load_experiment(HERE / "replay.yaml")
    for tag, (bed, q) in CONTROLS.items():
        m = terrain(bed)
        c = Corridor(m)
        path = FOLDER / tag
        log = pd.read_csv(path.with_suffix(".csv")).drop(columns="wall_s")
        np.testing.assert_equal(log.cfl.values, 0.5)
        passed = converged(log, q)
        events.append(log.assign(tag=tag))
        rec.append(
            {
                "tag": tag,
                "surface": bed,
                "q_m3_s": q,
                "cfl": 0.5,
                "passed": passed,
                "end_s": log.t_s.iloc[-1],
                "max_residual_m3": log.error_m3.abs().max(),
                "outlet_error_pct": 100 * (log.tail(3).outflow_m3_s / q - 1).abs().max(),
                "l1_volume_change": log.tail(3).l1_volume_fraction.max(),
            }
        )
        if not passed:
            continue
        with np.load(path.with_suffix(".npz")) as f:
            np.testing.assert_allclose(f["z"], m["z"], atol=1e-8, rtol=0)
            np.testing.assert_equal(float(f["q"]), q)
            assert f["mesh"] == c.digest
            area = f["areas"]
            h = f["h"]
            wet = c.connected(h)
            tau = bottom_stress(h, f["hu"], f["hv"], exp.network.manning_n[m["r"]])
            for k in ("h", "hu", "hv"):
                archive[tag + "_" + k] = f[k]
        # Only the original crest solution has an accepted direct comparator at this point.
        base = None
        if tag == "crest":
            with np.load(OUT / "flow/cells.npz") as f:
                assert f["q"][-1] == q
                base = (f["active"][-1], f["h"][-1], f["tau"][-1])
        for z in (8, 18):
            region = np.floor(m["s"] * 20 / m["length"]) == z - 1

            def measures(mask, depth, stress, region=region, area=area):
                use = region & mask
                a = area[use]
                return np.array(
                    [a.sum(), np.average(depth[use], weights=a), np.average(stress[use], weights=a)]
                )

            half = measures(wet, h, tau)
            original = measures(*base) if base is not None else np.full(3, np.nan)
            for k, v, r in zip(
                ["connected_m2", "mean_depth_m", "mean_stress_pa"], half, original, strict=True
            ):
                rows.append(
                    {
                        "tag": tag,
                        "zone": z,
                        "measure": k,
                        "at_cfl_0_5": v,
                        "at_cfl_1": r,
                        "change_pct": 100 * (v / r - 1),
                    }
                )
    pd.concat(events, ignore_index=True).to_csv(dest / "balance.csv", index=False)
    pd.DataFrame(rec).to_csv(dest / "control.csv", index=False)
    assert len(rows) > 0
    pd.DataFrame(rows).to_csv(dest / "zones.csv", index=False)
    np.savez_compressed(dest / "states.npz", **archive)
    print(pd.DataFrame(rec).to_string(index=False))
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("tag", choices=[*CONTROLS, "check"])
    a = p.parse_args()
    if a.tag == "check":
        check()
    else:
        calculate(a.tag)
