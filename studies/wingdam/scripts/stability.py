"""Keep absolute inventory separate from conditional survival and rank spread across cases."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from goldflow.hydrology.streamlines import Triangles
from goldflow.particles import critical_shear

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT.parents[1] / "outputs/wingdam_cycles"
# Include every change to hydraulic geometry, flow reduction, drag and routing.
# The interpolation check duplicates the reference forcing at the main crests
# and is a numerical control only. Bed and release changes are scored separately.
HYDRAULIC = [
    "anuga",
    "paths",
    "mixing",
    "smooth",
    "wet_area",
    "rectangular",
    "widening",
    "rect_n035",
    "rect_n055",
    "coarse",
    "cut",
    "fine",
    "strickler",
    "li_liu",
    "paths_coarse",
    "paths_cut",
    "paths_fine",
    "paths_filter",
    "paths_linear",
    "paths_linear_coarse",
    "paths_linear_fine",
    "paths_linear_cut",
]


def extra_trials(folder, *, zones=False):
    frames = [pd.read_csv(folder / ("stress_zones.csv" if zones else "stress_trials.csv"))]
    for name in (
        "controls",
        "coarse",
        "cut",
        "fine",
        "linear",
        "linear_coarse",
        "linear_cut",
        "linear_fine",
    ):
        file = folder / "paths" / name / ("zone_trials.csv" if zones else "trials.csv")
        frames.append(pd.read_csv(file))
    return pd.concat(frames, ignore_index=True)


def why_still(folder):
    """Classify unchanged IDs by exposure opportunity, without rerunning their history."""
    network = pd.read_csv(ROOT / "derived/network.csv")
    ends = np.r_[0.0, network.length_m.cumsum()]
    main = pd.read_csv(folder / "hydraulics.csv").shear_pa.to_numpy().reshape(35, -1)
    with np.load(folder / "flow/cells.npz") as archive:
        q = pd.read_csv(folder / "daily.csv").q_m3_s.to_numpy()[:35]
        where = np.searchsorted(archive["q"], q)
        np.testing.assert_array_equal(archive["q"][where], q)
        tri = Triangles(
            archive["xy"], archive["cells"], archive["s"] < 0, archive["s"] >= archive["length"]
        )
        connected = np.stack([tri.route_mask(wet) for wet in archive["active"]])
        np.testing.assert_array_equal(
            connected.sum(axis=1), pd.read_csv(folder / "paths/flux_projection.csv").connected
        )
        direct = np.where(connected, archive["tau"], 0.0)[where]
    rows = []
    for name, stress in (("anuga", main), ("paths", direct)):
        with np.load((folder / "paths" if name == "paths" else folder) / "trajectories.npz") as t:
            state, dist = t["states"], t["distance_m"]
            rest = np.isin(state, [3, 4]) & (dist > 0)
            r = t["remobilizations"]
            cover = t["cover_m"]
            positions = t["cell"] if name == "paths" else t["reach"]
            critical = critical_shear(t["diameter_m"], 19320)
            station = ends[t["reach"][1]] + t["offset_m"][1]
            z = 1 + np.minimum(19, (20 * station / ends[-1]).astype(int))
            for day in (35, 105):
                keep = rest[1] & rest[day - 1] & (r[day - 1] == r[1])
                # Every parcel considered here lies at the same position on every tested day.
                assert (dist[1, keep] == dist[day - 1, keep]).all()
                assert (positions[2:day, keep] == positions[1, keep]).all()
                start = np.flatnonzero(keep)
                tested = stress[(np.arange(2, day) % 35)[:, None], positions[1, keep]]
                can = tested > critical[keep]
                blocked = cover[2:day, keep] > 0
                subcritical = ~can.any(axis=0)
                shielded = ~subcritical & ~(can & ~blocked).any(axis=0)
                other = ~(subcritical | shielded)
                rows.append(
                    pd.DataFrame(
                        {
                            "routing": name,
                            "day": day,
                            "zone": z[keep],
                            "id": start,
                            "reach": t["reach"][1, keep],
                            "station_m": station[keep],
                            "diameter_mm": t["diameter_m"][keep] * 1000,
                            "stress_max_pa": tested.max(axis=0),
                            "critical_pa": critical[keep],
                            "initial_cover_m": cover[1, keep],
                            "final_cover_m": cover[day - 1, keep],
                            "days_above": can.sum(axis=0),
                            "days_exposed_above": (can & ~blocked).sum(axis=0),
                            "always_subcritical": subcritical,
                            "covered_when_above": shielded,
                            "exposed_above_without_restart": other,
                        }
                    )
                )
    detail = pd.concat(rows)
    detail.to_csv(folder / "survivors.csv", index=False)
    scores = detail.groupby(["routing", "day", "zone"]).agg(
        stayed=("id", "count"),
        always_subcritical=("always_subcritical", "sum"),
        covered_when_above=("covered_when_above", "sum"),
        exposed_above_without_restart=("exposed_above_without_restart", "sum"),
        initially_covered=("initial_cover_m", lambda x: (x > 0).sum()),
        median_final_cover_m=("final_cover_m", "median"),
    )
    assert np.array_equal(scores.stayed, scores.iloc[:, 1:4].sum(axis=1))
    scores.to_csv(folder / "survivor_mechanisms.csv")
    print(scores.iloc[:, :5].groupby(level=[0, 1]).sum())


def compare(folder):
    base = pd.read_csv(folder / "zone_trials.csv")
    routed = pd.read_csv(folder / "paths/zone_trials.csv").assign(scenario="paths")
    stress = extra_trials(folder, zones=True)
    panel = pd.concat([base, routed[base.columns], stress[base.columns]], ignore_index=True)
    if panel.duplicated(["scenario", "seed", "zone"]).any():
        raise ArithmeticError("Repeated scenario, seed or zone")
    edge = pd.read_csv(folder / "zones.csv")[["zone", "from_m", "to_m"]].set_index("zone")
    ranks = []
    for d in (35, 105):
        v = f"same_d{d}_n"
        summary = panel.groupby(["scenario", "zone"]).agg(
            seeds=("seed", "nunique"),
            anchor_mean_n=("anchor_n", "mean"),
            mean_n=(v, "mean"),
            min_n=(v, "min"),
            max_n=(v, "max"),
        )
        available = summary.anchor_mean_n.replace(0, np.nan)
        summary["pooled_survival"] = summary.mean_n / available
        positive = summary.mean_n > 0
        for col, rank in (("mean_n", "rank_count"), ("pooled_survival", "rank_survival")):
            summary[rank] = (
                summary.groupby("scenario")[col].rank(ascending=False, method="min").where(positive)
            )
        by_seed = panel.groupby(["scenario", "seed"])[v].rank(ascending=False, method="min")
        summary["seeds_in_first_three"] = (
            panel.assign(top=(by_seed <= 3) & (panel[v] > 0))
            .groupby(["scenario", "zone"])
            .top.sum()
        )
        summary = summary.reset_index().join(edge, on="zone")
        ranks.append(summary.assign(day=d))
    result = pd.concat(ranks)
    result.to_csv(folder / "stability.csv", index=False)
    indicators = []
    for d in (35, 105):
        mat = result[(result.day == d) & result.scenario.isin(HYDRAULIC)]
        pivot = mat.pivot(index="zone", columns="scenario", values="rank_count")
        pivot = pivot[HYDRAULIC]
        out = edge.join(pivot.add_prefix("rank_"))
        out["comparisons"] = len(pivot.columns)
        out["cases_top_3"] = pivot.le(3).sum(axis=1)
        out["cases_with_residents"] = pivot.notna().sum(axis=1)
        out["cases_top_5"] = pivot.le(5).sum(axis=1)
        out["rank_worst_including_empty"] = pivot.fillna(len(edge) + 1).max(axis=1)
        out["day"] = d
        indicators.append(out)
        print("Day", d, "zones by number of top-three appearances")
        print(
            out.nlargest(5, "cases_top_3")[
                ["rank_anuga", "rank_paths", "cases_top_3", "cases_top_5"]
            ]
        )
    pd.concat(indicators).to_csv(folder / "hydraulic_ranks.csv")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--output", type=Path, default=OUT)
    output = p.parse_args().output
    why_still(output)
    compare(output)
