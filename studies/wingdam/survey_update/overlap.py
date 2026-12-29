"""Compare the spatial distributions of continuously held parcels on a fixed grid."""

import argparse
from itertools import product

import numpy as np
import pandas as pd
import rasterio
from paired import OUT, SCENES, SEEDS, STUDY, ZONES
from results import SUMMARY
from scipy.stats import wasserstein_distance
from stability import member_table


def histogram(a, b, lower_left, dx, shift):
    """Cell overlap of two probability distributions with different particle totals."""
    na, nb = len(a), len(b)
    if not na or not nb:
        return np.nan, np.nan
    pos = np.vstack((a, b)) - np.array(lower_left) - dx * np.array(shift)
    ij = np.floor(pos / dx).astype(np.int64)
    # Size one for each occupied cell, independent of its spatial index.
    _, grid = np.unique(ij, axis=0, return_inverse=True)
    grid = grid.ravel()
    p = np.bincount(grid[:na], minlength=1 + grid.max()) / na
    q = np.bincount(grid[na:], minlength=1 + grid.max()) / nb
    f = np.minimum(p, q).sum()
    np.testing.assert_allclose(f, 1 - np.sum(np.abs(p - q)) / 2, atol=1e-12)
    return f, int(np.count_nonzero(p * q))


def scores(base, test, origin):
    u, v = len(base), len(test)
    baseline = base[["x_m", "y_m"]].values
    sample = test[["x_m", "y_m"]].values
    station_w1 = wasserstein_distance(base.station_m, test.station_m) if u and v else np.nan
    for dx in (5, 10, 20):
        offset = list(product((0, 0.5), repeat=2))
        overlaps = [histogram(baseline, sample, origin, dx, shift) for shift in offset]
        ratios = [v[0] for v in overlaps]
        yield {
            "count_a": u,
            "count_b": v,
            "station_w1_m": station_w1,
            "grid_m": dx,
            "both_occupied_cells": overlaps[0][1],
            "overlap_pct": 100 * ratios[0],
            "min_offset_pct": 100 * min(ratios),
            "max_offset_pct": 100 * max(ratios),
        }


def evaluate(preview=False):
    data = {}
    with rasterio.open(STUDY / "derived/elevation.tif") as ds:
        l, b, r, t = ds.bounds
        assert ds.crs.to_epsg() == 3157 and (t - b) % 10 == 0 and (r - l) % 10 == 0
    for case in ("combined",) if preview else SCENES:
        for method in ("linear", "cell"):
            members = member_table(case, method)
            data[case, method] = members[members.held_d105]

    def rows():
        for z in ZONES:
            ref = data["combined", "linear"]
            ref = ref[ref.zone == z]
            assert len(ref) > 0 and ref.seed.nunique() == SEEDS
            for (case, method), group in data.items():
                subset = group[group.zone == z]
                for split in ("all", "even-odd", "odd-even"):
                    a, other = ref, subset
                    if split != "all":
                        even = split.startswith("even")
                        a = ref[(ref.seed % 2 == 0) == even]
                        other = subset[(subset.seed % 2 == 0) != even]
                    for record in scores(a, other, (l, b)):
                        if split == "all" and (case, method) == ("combined", "linear"):
                            np.testing.assert_allclose(record["overlap_pct"], 100)
                            assert record["station_w1_m"] == 0
                        yield {"zone": z, "case": case, "method": method, "seeds": split, **record}

    table = pd.DataFrame(rows())
    print(
        table.query("grid_m==10 and (seeds=='all' or (case=='combined' and method=='linear'))")
        .round(2)
        .to_string(index=False)
    )
    if not preview:
        # All focus sites should lie inside one of the independently exported map cells.
        with rasterio.open(OUT / "Residence.tif") as ds:
            assert ds.bounds == (l, b, r, t)
            for (case, method), group in data.items():
                band = ds.descriptions.index(f"{case}_{method}_held_d105") + 1
                actual = ds.read(band, masked=True).filled(0)
                a = np.zeros_like(actual)
                ix = ((group.x_m - l) // 10).astype(int)
                iy = ((t - group.y_m) // 10).astype(int)
                np.add.at(a, (iy, ix), 1 / SEEDS)
                np.testing.assert_array_equal(a, actual)
                # Boundary-aligned points could belong to a different row if raster
                # indices were computed bottom-up. Confirm the indices used here.
                np.testing.assert_array_equal((group.y_m - b) // 10, ds.height - 1 - iy)
        table.to_csv(SUMMARY / "overlap.csv", index=False, float_format="%.10g")
    return table


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--preview", action="store_true")
    evaluate(p.parse_args().preview)
