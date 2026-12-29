"""Paired Monte Carlo variation, stop histories, window placement and cover context."""

import argparse
from itertools import pairwise

import numpy as np
import pandas as pd
import shapely as sh
from paired import HERE, OUT, SCENES, SEEDS, STUDY, ZONES
from results import SUMMARY, experiments
from terrain.catalog import route_and_zones

ROUTE, _ = route_and_zones()
SPAN = ROUTE.length / 20
N_RESAMPLES = 20000


def ratio(a, b):
    """Percent. Undefined for an empty cohort."""
    return np.divide(
        100.0 * a,
        b,
        out=np.full(np.broadcast_shapes(np.shape(a), np.shape(b)), np.nan),
        where=np.asarray(b) > 0,
    )


def cluster_intervals(table, weights):
    """Resample full pairs of releases, preserving the coupling between the zones."""

    def series(col, zone):
        t = table[table.zone == zone].set_index("seed")[col].sort_index()
        np.testing.assert_array_equal(t.index, 42026 + np.arange(SEEDS))
        return t.to_numpy()

    end = 105 if "same_d105_n" in table.columns else 28
    situations = [
        (2, d, "anchor_n", f"same_d{d}_n") for d in ([35, 70, 105] if end == 105 else [28])
    ]
    if end == 105 and "spring_held_n" in table:
        situations.append((35, 105, "rest_d35_n", "spring_held_n"))
    for start, end, anchor, final in situations:
        row = {"cohort_day": start, "endpoint_day": end}
        count, survival = [], []
        for zone in ZONES:
            before, after = series(anchor, zone), series(final, zone)
            count.append(after)
            survival.append(ratio(weights @ after, weights @ before))
            row[f"zone{zone:02}_eligible"] = before.mean()
            row[f"zone{zone:02}_held"] = after.mean()
            row[f"zone{zone:02}_pct"] = ratio(after.sum(), before.sum()).item()
            row[f"zone{zone:02}_all_rest"] = series(f"rest_d{end}_n", zone).mean()
        contrast = count[0] - count[1]
        row["z08_more_n"] = int(np.sum(contrast > 0))
        row["ties_n"] = int(np.sum(contrast == 0))
        row["z18_more_n"] = int(np.sum(contrast < 0))
        row["held_delta_08_minus_18"] = contrast.mean()
        row["pct_points_08_minus_18"] = row["zone08_pct"] - row["zone18_pct"]
        for name, dist in [
            ("held", weights @ contrast / SEEDS),
            ("pct_points", survival[0] - survival[1]),
        ]:
            finite = np.isfinite(dist)
            row[f"{name}_defined"] = int(finite.sum())
            # Avoid selectively dropping undefined bootstrap denominators.
            q025, q975 = np.quantile(dist, [0.025, 0.975]) if finite.all() else (np.nan, np.nan)
            row[f"{name}_mc025"] = q025
            row[f"{name}_mc975"] = q975
        yield row


def member_table(case, method):
    directory = OUT / "runs" / case / method
    with np.load(directory / "residents.npz") as f:
        t = pd.DataFrame(dict(f))
    assert t.seed.nunique() == SEEDS and not t.duplicated(["seed", "id"]).any()
    points = sh.points(t.x_m, t.y_m)
    t["projected_m"] = sh.line_locate_point(ROUTE, points)
    t["offset_m"] = sh.distance(ROUTE, points)
    t["shift_m"] = t.projected_m - t.station_m
    t["projected_zone"] = 1 + np.floor(t.projected_m / SPAN).clip(0, 19).astype(int)
    np.testing.assert_array_equal(t.zone, 1 + np.floor(t.station_m / SPAN).clip(0, 19))
    if method == "reach":
        np.testing.assert_allclose(t.shift_m, 0, atol=1e-6)
    return t.assign(case=case, method=method)


def summarize(df):
    valid = df[df.held_d105]
    return {
        "anchor_n": len(df) / SEEDS,
        "held_n": len(valid) / SEEDS,
        "held_d35": df.held_d35.sum() / SEEDS,
        "held_d70": df.held_d70.sum() / SEEDS,
        "survival_pct": ratio(len(valid), len(df)).item(),
        "held_covered_n": valid.cover_d105_m.gt(0).sum() / SEEDS,
        "median_held_cover_mm": valid.cover_d105_m.median() * 1000,
        "median_held_anchor_cover_mm": valid.anchor_cover_m.median() * 1000,
        "seeds_with_held": valid.seed.nunique(),
    }


def subzones(t):
    """Four equal parts of a reporting zone give coarse spatial support."""
    for z in ZONES:
        left = (z - 1) * SPAN
        edges = np.linspace(left, z * SPAN, 5)
        original = t[t.zone == z]
        check = 0
        for k, (low, high) in enumerate(pairwise(edges)):
            subset = original[original.station_m.ge(low) & original.station_m.lt(high)]
            check += len(subset)
            yield {"zone": z, "part": k + 1, "from_m": low, "to_m": high, **summarize(subset)}
        assert check == len(original)


def displacements(t):
    """Perturb both upstream and downstream reporting cuts equally, leaving flow fixed."""
    for z in ZONES:
        for basis, shifts in [
            ("simulation", [-SPAN / 2, -SPAN / 4, -15, -4, 0, 4, 15, SPAN / 4, SPAN / 2]),
            ("reprojection check", [0]),
        ]:
            s = t.station_m if basis == "simulation" else t.projected_m
            for delta in shifts:
                low, high = (z - 1) * SPAN + delta, z * SPAN + delta
                nearby = t[(s >= low) & (s < high)]
                yield {
                    "zone": z,
                    "basis": basis,
                    "shift_m": delta,
                    "from_m": low,
                    "to_m": high,
                    **summarize(nearby),
                }


def history(t):
    for zone in range(1, 21):
        part = t[t.zone == zone]
        first = np.bincount(part.first_restart_day, minlength=106)
        n = len(part)
        for d in range(2, 106):
            n -= first[d]
            yield {
                "zone": zone,
                "day": d,
                "eligible_n": len(part) / SEEDS,
                "held_n": n / SEEDS,
                "first_restarts_n": first[d] / SEEDS,
                "survival_pct": ratio(n, len(part)).item(),
            }
        assert n == part.held_d105.sum()


def site_context(case):
    """Compare the scales without treating geologic cover as a surveyed scour depth."""
    net = pd.read_csv(STUDY / "derived/network.csv")
    hydro = pd.read_csv(OUT / "runs" / case / "reach/hydraulics.csv")
    sonic = (
        pd.read_csv(HERE / "water/seismic_crossing.csv").query("feature=='route crossing'").iloc[0]
    )
    stations = [
        (
            "Zone 18 SL15-5",
            sonic.station_m,
            sonic.route_offset_m,
            sonic.surface_to_rock_m,
            "Survey surface to interpreted deep rock",
        )
    ]
    drift = pd.read_csv(HERE / "water/drift1959.csv").query(
        "method=='Melvin and north' and position=='arrow'"
    )
    for r in drift.itertuples():
        stations.append(
            (
                "Near Zone 08 " + r.spread,
                r.nearest_station_m,
                r.route_offset_m,
                r.minimum_drift_m,
                "Historical minimum estimate on nearby bank",
            )
        )
    for name, s, offset, cover, status in stations:
        reach = np.searchsorted(net.station_end_m, s)
        cells = hydro[hydro.reach == reach]
        assert len(cells) == 35
        peak = cells.scour_scale_m.max()
        yield {
            "site": name,
            "station_m": s,
            "offset_m": offset,
            "geologic_cover_m": cover,
            "interpretation": status,
            "nearest_reach": reach,
            "max_filtered_stress_pa": cells.scour_shear_pa.max(),
            "proxy_host_m": cells.host_d50_m.iloc[0],
            "max_shields": cells.theta.max(),
            "max_scour_scale_m": peak,
            "q95_single_rank_m": -np.log(0.05) * peak,
            "q99_single_rank_m": -np.log(0.01) * peak,
            "capped_days": cells.scale_capped.sum(),
            "assigned_open_slots": 0,
        }


def main(preview=False):
    jobs = list(experiments(preview))
    tables = {key: [] for key in ("comparisons", "quartiles", "shift", "residence", "rock_context")}
    rng = np.random.default_rng(8701)
    weights = rng.multinomial(SEEDS, np.full(SEEDS, 1 / SEEDS), size=N_RESAMPLES)
    for case, method in jobs:
        data = pd.read_csv(OUT / "runs" / case / method / "zones_by_seed.csv")
        intervals = pd.DataFrame(cluster_intervals(data, weights))
        tables["comparisons"].append(intervals.assign(case=case, method=method))
        if case not in SCENES:
            continue
        t = member_table(case, method)
        for name, fn in [("quartiles", subzones), ("shift", displacements), ("residence", history)]:
            v = pd.DataFrame(fn(t)).assign(case=case, method=method)
            tables[name].append(v)
        if method == "reach":
            tables["rock_context"].append(pd.DataFrame(site_context(case)).assign(case=case))
    for name, items in tables.items():
        tab = pd.concat(items, ignore_index=True)
        if not preview:
            SUMMARY.mkdir(exist_ok=True, parents=True)
            tab.to_csv(SUMMARY / f"{name}.csv", index=False, float_format="%.11g")
        if name == "comparisons":
            print(
                tab[tab.case.isin(SCENES) & (tab.endpoint_day == 105) & (tab.method == "linear")]
                .round(3)
                .to_string(index=False)
            )
        if name == "rock_context":
            print(tab.round(4).to_string(index=False))
        if name == "quartiles":
            print(
                tab.query("method=='linear' and case=='combined'").round(2).to_string(index=False)
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--preview", action="store_true")
    main(p.parse_args().preview)
