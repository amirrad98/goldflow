"""Check lateral path dependence using local grain mobility on the original 2-D mesh."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from goldflow.core.models import State
from goldflow.cycles import load_experiment
from goldflow.mesh_cycles import trajectories

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT.parents[1] / "outputs/wingdam_cycles"
sys.path.insert(0, str(ROOT))
from scripts.floods import DAYS, by_size, by_zone


def summarize(r, seed):
    t = r.trace
    df = r.daily()
    d = t.particles.diameter_m == 0.003
    first = (t.reach[2] == 41) & (t.states[2] == State.DEPOSITED) & d
    return {
        "seed": seed,
        "anchor_n": t.resting(r.exp.anchor).sum(),
        "r41_surface_3mm_first_crest": first.sum(),
        "past_r41_3mm_d3": (d & (t.reach[2] > 41)).sum(),
        "r41_surface_still_d35": (first & t.persisted(2, 34)).sum(),
        "r41_surface_still_d105": (first & t.persisted(2, 104)).sum(),
        "mass_error_kg": df.mass_error_kg.abs().max(),
        **{
            f"{name}_d{k}_n": df[name + "_n"].iloc[k - 1]
            for k in (3, 28, 35, 70, 105)
            for name in ("rest", "persistent", "exited", "never_moved", "moving", "buried")
        },
    }


def save_reference(folder, planar, replay, days=DAYS):
    replay.write(folder, planar=planar)
    by_zone(replay, days).to_csv(folder / "zones.csv", index=False)
    by_size(replay, days).to_csv(folder / "sizes.csv", index=False)


def residents(seed, planar, replay):
    """Store the original positions and identity of every eligible ID across seeds."""
    t, e = planar.trace, replay.exp
    k = e.anchor
    ids = np.flatnonzero(t.resting(k))
    data = pd.DataFrame(
        {
            "seed": seed,
            "id": ids,
            "x_m": planar.xy[k, ids, 0],
            "y_m": planar.xy[k, ids, 1],
            "station_m": e.stations[t.reach[k, ids]] + t.offset_m[k, ids],
            "diameter_mm": 1000 * t.particles.diameter_m[ids],
        }
    )
    for day in (35, 70, 105):
        same = t.persisted(k, day - 1)
        np.testing.assert_array_equal(planar.xy[k, same], planar.xy[day - 1, same])
        data[f"held_d{day}"] = same[ids]
    return data


def save_residents(folder, tables):
    inventory = pd.concat(tables, ignore_index=True)
    if inventory.duplicated(["seed", "id"]).any():
        raise ValueError("Duplicate ID in the starting population")
    np.savez_compressed(folder / "residents.npz", **{k: inventory[k].to_numpy() for k in inventory})


def run(output, seeds):
    exp = load_experiment(ROOT / "cycles.yaml")
    folder = output / "paths"
    folder.mkdir(exist_ok=True, parents=True)
    trials = []
    zones = []
    inventory = []
    path = output / "flow/cells.npz"
    (folder / "source.json").write_text(
        json.dumps(
            {
                "cells_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                "config": "studies/wingdam/cycles.yaml",
                "crs": "EPSG:3157",
                "seeds": seeds,
                "routing": "2D no-dispersion limit using conservative face directions and local solver stress",
                "scour": "Same reach-scale scour forcing as primary. No mapped rock slots.",
                "segment_sample": "First four IDs in each grain class, active travel only.",
            },
            indent=2,
        )
        + "\n"
    )
    for j, (seed, planar, r) in enumerate(trajectories(exp, path, folder, seeds)):
        row = summarize(r, seed)
        trials.append(row)
        zones.append(by_zone(r).assign(seed=seed))
        inventory.append(residents(seed, planar, r))
        if not j:
            save_reference(folder, planar, r)
        print(
            seed,
            *(
                row[k]
                for k in ("anchor_n", "persistent_d35_n", "persistent_d105_n", "exited_d105_n")
            ),
            flush=True,
        )
    pd.DataFrame(trials).to_csv(folder / "trials.csv", index=False)
    panel = pd.concat(zones)
    panel.to_csv(folder / "zone_trials.csv", index=False)
    scores = panel.groupby("zone", as_index=False).agg(
        anchor_mean_n=("anchor_n", "mean"),
        mean_d35_n=("same_d35_n", "mean"),
        mean_d105_n=("same_d105_n", "mean"),
        min_d105_n=("same_d105_n", "min"),
        max_d105_n=("same_d105_n", "max"),
    )
    for day in (35, 105):
        v = scores[f"mean_d{day}_n"]
        scores[f"rank_d{day}"] = v.rank(method="min", ascending=False).where(v > 0)
    scores.to_csv(folder / "zone_sensitivity.csv", index=False)
    save_residents(folder, inventory)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=OUT)
    parser.add_argument("--seeds", type=int, default=16)
    args = parser.parse_args()
    if args.seeds < 1:
        raise ValueError("At least one seed required")
    run(args.output, args.seeds)
