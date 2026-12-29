"""Cross the two surface models with three sediment interpretations on the same dated flows.

A different bed can change the first landings themselves. Compare spatial distributions
of the resulting cohorts, never assert that the same grains reached both targets.
"""

from itertools import product

import numpy as np
import pandas as pd
import rasterio
from numpy.testing import assert_array_equal as equal
from paired import SEEDS, STUDY, ZONES
from sequence import CROSS, CROSSED, REFERENCE, directory, source
from sequence_check import residents, scores, verify
from stability import N_RESAMPLES, SPAN, cluster_intervals, ratio, subzones
from verify import check_water


def compare(samples, origin, dx):
    """Minimum normalized share over all supplied cases in every non-overlapping square."""
    rows = []
    for case, part in samples.items():
        n = len(part)
        if n == 0:
            raise ValueError(f"No survivors to normalize for {case}")
        ij = np.floor((part[["x_m", "y_m"]].to_numpy() - origin) / dx).astype(int)
        indices, counts = np.unique(ij, axis=0, return_counts=True)
        row = pd.Series(counts, index=pd.MultiIndex.from_arrays(indices.T), name=case)
        assert row.sum() == n
        rows.append(row)
    raw = pd.concat(rows, axis=1).fillna(0).astype(int).sort_index()
    shares = raw.div(raw.sum(axis=0), axis=1)
    np.testing.assert_allclose(shares.sum(), 1)
    # Compute common area in probability space. This is not intersection of particle IDs.
    floor = shares.min(axis=1)
    assert 0 <= floor.sum() <= 1 + 1e-12
    grid = raw.copy()
    grid["common_pct"] = floor * 100
    grid["represented"] = raw.gt(0).sum(axis=1)
    grid["min_per_run"] = raw.min(axis=1) / SEEDS
    grid["max_per_run"] = raw.max(axis=1) / SEEDS
    grid["easting_sw_m"], grid["northing_sw_m"] = (np.array(list(raw.index)) * dx + origin).T
    grid["cell_m"] = dx
    equal(grid.represented == len(samples), grid.common_pct > 0)
    for k in samples:
        grid[k + "_pct"] = 100 * shares[k]
    return grid.reset_index(drop=True)


def summarize(data, origin):
    grids, results = [], []
    for z in ZONES:
        samples = {k: d[(d.zone == z) & d.held_d105] for k, d in data.items()}
        for dx in (5, 10, 20):
            for i, j in product((0, 0.5), repeat=2):
                grid = compare(samples, origin + dx * np.array([i, j]), dx)
                if i == 0 and j == 0:
                    grids.append(grid.assign(zone=z))
                results.append(
                    {
                        "zone": z,
                        "cell_m": dx,
                        "east_shift_m": i * dx,
                        "north_shift_m": j * dx,
                        "occupied": len(grid),
                        "all_six" if len(samples) == 6 else "all_cases": (
                            grid.represented == len(samples)
                        ).sum(),
                        "shared_pct": grid.common_pct.sum(),
                    }
                )
    return pd.concat(grids, ignore_index=True), pd.DataFrame(results)


def paired(groups=CROSSED):
    rng = np.random.default_rng(8701)
    weights = rng.multinomial(SEEDS, np.full(SEEDS, 1 / SEEDS), size=N_RESAMPLES)
    result = []
    for k in groups:
        path = directory("chronological", "linear", k)
        runs = pd.read_csv(path / "zones_by_seed.csv")
        result.append(pd.DataFrame(cluster_intervals(runs, weights)).assign(treatment=k))
    return pd.concat(result, ignore_index=True)


def per_release(rows, section):
    first = rows.station_m.lt(section).groupby(level="seed")
    tab = first.agg(["sum", "size"]).reindex(42026 + np.arange(SEEDS), fill_value=0)
    return np.column_stack((tab["sum"], tab["size"] - tab["sum"]))


def conditional_contrast(before, after, weights):
    """Compare survival within each half. Resample both halves of each release together."""
    if (after > before).any() or (after < 0).any():
        raise ValueError("A continuous survivor must belong to the initial cohort")
    rates = ratio(after.sum(axis=0), before.sum(axis=0))
    samples = ratio(weights @ after, weights @ before)
    gap = samples[:, 0] - samples[:, 1]
    # A resample without an arrival on one side has no paired contrast.
    valid = np.isfinite(gap)
    limits = np.quantile(gap[valid], [0.025, 0.975]) if valid.any() else (np.nan, np.nan)
    return {
        "survival_upstream_pct": rates[0],
        "survival_downstream_pct": rates[1],
        "survival_pp_up_minus_down": rates[0] - rates[1],
        "survival_pp_mc025": limits[0],
        "survival_pp_mc975": limits[1],
        "paired_resamples": valid.sum(),
    }


def parts(data):
    """Within-zone pattern. Keep outer endpoints fixed as the midpoint moves."""
    rng = np.random.default_rng(8701)
    weights = rng.multinomial(SEEDS, np.full(SEEDS, 1 / SEEDS), size=N_RESAMPLES)
    quarters, halves = [], []
    for k, d in data.items():
        tab = pd.DataFrame(subzones(d.reset_index()))
        tab["treatment"] = k
        tab["share_pct"] = 100 * tab.held_n / tab.groupby("zone").held_n.transform("sum")
        quarters.append(tab)
        for zone in ZONES:
            cohort = d[d.zone == zone]
            floor = (zone - 1) * SPAN
            mid = floor + SPAN / 2
            assert cohort.station_m.between(floor, floor + SPAN, inclusive="left").all()
            held = cohort[cohort.held_d105]
            for shift in (-10, -5, 0, 5, 10):
                cut = mid + shift
                upstream = held.station_m.lt(cut)
                count = upstream.sum()

                before, after = per_release(cohort, cut), per_release(held, cut)
                equal(before.sum(), len(cohort))
                equal(after.sum(), len(held))
                delta = after[:, 0] - after[:, 1]
                assert delta.sum() == 2 * count - len(held)
                if shift == 0:
                    equal(count, SEEDS * tab[(tab.zone == zone) & tab.part.le(2)].held_n.sum())
                halves.append(
                    {
                        "zone": zone,
                        "treatment": k,
                        "shift_m": shift,
                        "from_m": floor,
                        "cut_m": cut,
                        "to_m": floor + SPAN,
                        "day2_upstream_n": cohort.station_m.lt(cut).sum(),
                        "day2_downstream_n": cohort.station_m.ge(cut).sum(),
                        "held_upstream_n": count,
                        "held_downstream_n": len(held) - count,
                        "upstream_pct": 100 * count / len(held),
                        "downstream_pct": 100 * (1 - count / len(held)),
                        "upstream_more_seeds": (delta > 0).sum(),
                        "tied_seeds": (delta == 0).sum(),
                        "downstream_more_seeds": (delta < 0).sum(),
                        **conditional_contrast(before, after, weights),
                    }
                )
    return pd.concat(quarters, ignore_index=True), pd.DataFrame(halves)


def verify_cases():
    tally, summaries, data = [], [], {}
    for k, (surface, contact) in CROSSED.items():
        print("Checking", k, flush=True)
        path = directory("chronological", "linear", k)
        tally.append(verify("chronological", "linear", k))
        scene = scores(path, k, "linear").drop(columns=["order", "method"])
        record = residents(path)
        part = (
            record.groupby("zone")
            .held_d105.agg(["size", "sum"])
            .reindex(range(1, 21), fill_value=0)
        )
        equal(part["size"], scene.day2 * SEEDS)
        equal(part["sum"], scene.day105 * SEEDS)
        for day in (35, 70, 105):
            equal(
                record.groupby("zone")[f"held_d{day}"].sum().reindex(range(1, 21), fill_value=0),
                scene[f"day{day}"] * SEEDS,
            )
        scene["eligible_n"] = part["size"].to_numpy()
        scene["held_n"] = part["sum"].to_numpy()
        summaries.append(scene.assign(treatment=k, surface=surface, contact=contact))
        data[k] = record
    return pd.DataFrame(tally), pd.concat(summaries, ignore_index=True), data


def main():
    with rasterio.open(STUDY / "derived/elevation.tif") as ds:
        assert ds.crs.to_epsg() == 3157
        origin = np.array([ds.bounds.left, ds.bounds.bottom])
    # The 1939 profile solutions are checked in verify.py.
    water = check_water(
        [(f"relief{y}", f"relief{y}") for y in (1938, 1940)],
        lambda tag: source(int(tag[-4:]), "profile_combined"),
    )
    assert len(water) == 53
    audit, results, cohorts = verify_cases()
    assert audit.case.tolist()[0] == REFERENCE
    cells, sensitivity = summarize(cohorts, origin)
    quarters, halves = parts(cohorts)
    for f, table in [
        ("verified_flows", water),
        ("verified", audit),
        ("summary", results),
        ("differences", paired()),
        ("quarters", quarters),
        ("halves", halves),
        ("cells", cells),
        ("shifts", sensitivity),
    ]:
        table.to_csv(CROSS / (f + ".csv"), index=False, float_format="%.12g")
    print(results[results.zone.isin(ZONES)].round(2).to_string(index=False))
    print(sensitivity.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
