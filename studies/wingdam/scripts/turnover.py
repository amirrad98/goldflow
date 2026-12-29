"""Check continuous residence, replacement and sensitivity to the zone boundaries."""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from goldflow.analysis.residence import zone_turnover
from goldflow.cycles import hydraulics, load_experiment, replay

STUDY = Path(__file__).resolve().parents[1]
OUT = STUDY.parents[1] / "outputs/wingdam_cycles"
sys.path.insert(0, str(STUDY))
from hydro2d.routes import trajectories

DAYS = np.array([2, 35, 70, 105])
ROUTES = ("anuga", "paths")
SEEDS = range(42026, 42042)


def snapshot(t, edges):
    d = DAYS - 1
    loc = edges[t.reach[d]] + t.offset_m[d]
    rest = np.stack([t.resting(k) for k in d])
    return np.where(rest, loc, np.nan), t.remobilizations[d]


def build(folder):
    """Repeat both routes and retain the four inventories, indexed by trial and parcel."""
    e = load_experiment(STUDY / "cycles.yaml")
    fields = hydraulics(e)
    meta = {}
    saved = {key: [] for key in ROUTES}
    for seed, _, p in trajectories(e, folder / "flow/cells.npz", folder / "paths", len(SEEDS)):
        r = replay(e, seed=seed, flows=fields)
        a, b = r.trace, p.trace
        for x, y in (
            (a.particles.diameter_m, b.particles.diameter_m),
            (a.particles.mass_kg, b.particles.mass_kg),
            (a.release_s, b.release_s),
        ):
            np.testing.assert_array_equal(x, y)
        if not np.allclose(a.particles.mass_kg, 0.0002, atol=1e-15, rtol=0):
            raise ValueError("Expected a study release of 1 kg in equal parcels")
        for key, t in zip(ROUTES, (a, b)):
            if seed == SEEDS.start:
                dest = folder if key == "anuga" else folder / "paths"
                with np.load(dest / "trajectories.npz") as archived:
                    for name in (
                        "reach",
                        "offset_m",
                        "distance_m",
                        "states",
                        "cover_m",
                        "remobilizations",
                    ):
                        np.testing.assert_array_equal(getattr(t, name), archived[name])
            saved[key].append(snapshot(t, e.stations))
        print("Repeated seed", seed, flush=True)
    for key in ROUTES:
        loc, r = zip(*saved[key])
        meta[key + "_station_m"] = np.stack(loc)
        meta[key + "_restarts"] = np.stack(r)
    np.savez_compressed(
        folder / "inventories.npz",
        **meta,
        days=DAYS,
        seeds=list(SEEDS),
        length_m=e.stations[-1],
        mass_kg=a.particles.mass_kg,
    )


def histories(archive):
    n = float(archive["length_m"])
    edges = np.linspace(0, n, 21)
    mass = archive["mass_kg"]
    cols = []
    for key in ROUTES:
        for seed, loc, restarts in zip(
            SEEDS, archive[key + "_station_m"], archive[key + "_restarts"], strict=True
        ):
            zone = np.where(
                np.isfinite(loc), np.searchsorted(edges[1:-1], loc, side="right") + 1, 0
            )
            for i in range(3):
                for j in range(i + 1, 4):
                    delta = restarts[j] - restarts[i]
                    mask = (zone[i] > 0) & (delta == 0)
                    np.testing.assert_array_equal(loc[i, mask], loc[j, mask])
                    a = zone_turnover(zone[i], zone[j], delta, mass, 20)
                    cols.append(a.assign(routing=key, seed=seed, start=DAYS[i], end=DAYS[j]))
    return pd.concat(cols, ignore_index=True)


def windows(archive):
    length = float(archive["length_m"])
    step = length / 20
    cards = []
    for key in ROUTES:
        loc = archive[key + "_station_m"]
        r = archive[key + "_restarts"]
        mask = np.isfinite(loc[:, 0]) & (r[:, -1] == r[:, 0])
        retained = [np.sort(a[b]) for a, b in zip(loc[:, 0], mask)]
        # Compare complete windows only. Use the same half-open convention as the
        # map. A half-zone offset is separate from the one-metre moving scan.
        for width, spacing, offset in (
            (step, step, 0),
            (step, step, step / 2),
            (100, 1, 0),
            (step, 1, 0),
            (200, 1, 0),
            (250, 1, 0),
        ):
            x = np.arange(offset, length - width + 1e-6, spacing)
            counts = np.stack(
                [np.searchsorted(a, x + width) - np.searchsorted(a, x) for a in retained]
            )
            a = pd.DataFrame(
                {
                    "from_m": x,
                    "to_m": x + width,
                    "mean_n": counts.mean(axis=0),
                    "min_n": counts.min(axis=0),
                    "max_n": counts.max(axis=0),
                }
            )
            a["rank"] = a.mean_n.rank(method="min", ascending=False)
            cards.append(a.assign(routing=key, width_m=width, spacing_m=spacing, offset_m=offset))
    return pd.concat(cards, ignore_index=True)


def run(folder, recompute=False):
    if recompute:
        build(folder)
    with np.load(folder / "inventories.npz") as f:
        np.testing.assert_array_equal(f["days"], DAYS)
        np.testing.assert_array_equal(f["seeds"], list(SEEDS))
        table = histories(f)
        scan = windows(f)
    for key in ROUTES:
        path = folder if key == "anuga" else folder / "paths"
        target = pd.read_csv(path / "zone_trials.csv")
        if key == "anuga":
            target = target[target.scenario == key]
        target = target.sort_values(["seed", "zone"])
        rows = table[(table.routing == key) & (table.start == 2)]
        for d in (35, 105):
            group = rows[rows.end == d].sort_values(["seed", "zone"])
            np.testing.assert_array_equal(group.initial_n, target.anchor_n)
            np.testing.assert_array_equal(group.continuous_n, target[f"same_d{d}_n"])
    cols = ["initial_n", "continuous_n", "departed_n", "reworked_n", "arrived_n", "final_n"]
    np.testing.assert_array_equal(
        table.initial_n, table.continuous_n + table.departed_n + table.reworked_n
    )
    np.testing.assert_array_equal(
        table.final_n, table.continuous_n + table.arrived_n + table.reworked_n
    )
    scores = table.groupby(["routing", "start", "end", "zone"])[cols].mean()
    scores["survival"] = scores.continuous_n / scores.initial_n.replace(0, np.nan)
    table.to_csv(folder / "turnover_trials.csv", index=False)
    scores.to_csv(folder / "turnover.csv")
    scan.to_csv(folder / "windows.csv", index=False)
    print(scores[cols].groupby(level=[0, 1, 2]).sum().to_string())


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument(
        "--recompute", action="store_true", help="Rebuild inventories from the two solvers"
    )
    p.add_argument("--output", type=Path, default=OUT)
    args = p.parse_args()
    run(args.output, args.recompute)
