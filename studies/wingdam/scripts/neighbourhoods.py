"""Compare fixed-radius inventories at identical E,N positions across eight 2D routing experiments."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
import shapely as shp
from rasterio.transform import from_origin
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT.parents[1] / "outputs" / "wingdam_cycles"
GRIDS = ("main", "coarse", "fine", "cut")
CASES = tuple(k + "_" + grid for grid in GRIDS for k in ("cell", "linear"))
RADII = (12.5, 25, 50)
DAYS = (35, 105)
SEEDS = np.arange(42026, 42042)
RESOLUTION = 5
MISSING = -1


def path_for(root, key):
    stress, grid = key.split("_")
    parts = [stress if stress == "linear" else "", grid if grid != "main" else ""]
    return root / "paths" / "_".join(part for part in parts if part)


def route():
    table = pd.read_csv(ROOT / "derived/network.csv")
    return shp.LineString(
        np.vstack([table[["x0", "y0"]].values, table[["x1", "y1"]].iloc[-1].to_numpy()])
    )


def records(root, key, line):
    folder = path_for(root, key)
    with np.load(folder / "residents.npz", allow_pickle=False) as f:
        tab = pd.DataFrame(dict(f))
    np.testing.assert_array_equal(np.unique(tab.seed), SEEDS)
    if len(tab.drop_duplicates(["seed", "id"])) != len(tab) or not tab.id.between(0, 4999).all():
        raise ValueError("An eligible ID must be unique within a release")
    xy = tab[["x_m", "y_m"]].to_numpy()
    station = shp.line_locate_point(line, shp.points(xy))
    np.testing.assert_allclose(tab.station_m, station, rtol=0, atol=1e-6)
    zone = np.minimum(20, 1 + np.floor(20 * station / line.length).astype(int))
    if not np.all((~tab.held_d105 | tab.held_d70) & (~tab.held_d70 | tab.held_d35)):
        raise ValueError("Continuous residence cannot be regained")
    # Cross-check each of the 16 releases against the event ledger by zone.
    report = pd.read_csv(folder / "zone_trials.csv").set_index(["seed", "zone"]).sort_index()
    expected = pd.MultiIndex.from_product([SEEDS, range(1, 21)])
    np.testing.assert_array_equal(report.index, expected)
    index = tab.groupby(["seed", zone])
    np.testing.assert_array_equal(index.size().reindex(expected, fill_value=0), report.anchor_n)
    for d in (35, 70, 105):
        np.testing.assert_array_equal(
            index[f"held_d{d}"].sum().reindex(expected, fill_value=0), report[f"same_d{d}_n"]
        )
    # Verify positions and uninterrupted rest independently for the full example archive.
    sample = tab[tab.seed == SEEDS[0]]
    with np.load(folder / "trajectories.npz", allow_pickle=False) as a:
        eligible = (a["distance_m"][1] > 0) & np.isin(a["states"][1], [3, 4])
        np.testing.assert_array_equal(sample.id, np.flatnonzero(eligible))
        np.testing.assert_array_equal(sample[["x_m", "y_m"]], a["xy"][1, eligible])
        for d in (35, 70, 105):
            no_pickup = a["remobilizations"][d - 1] == a["remobilizations"][1]
            np.testing.assert_array_equal(sample[f"held_d{d}"], no_pickup[eligible])
    return tab


def bands(day, radius):
    return f"d{day}_r{radius:g}m_"


def count(xy, centres, radius):
    """Average count per 5,000-parcel release. Each centre defines its own overlapping disk."""
    n = cKDTree(xy).query_ball_point(centres, radius, return_length=True)
    # Verify reproducible samples of occupied centres and the largest count by brute force.
    rows = np.flatnonzero(n)
    for i in np.r_[rows[:: max(1, len(rows) // 9)], n.argmax()]:
        assert n[i] == (np.sum((xy - centres[i]) ** 2, axis=1) <= radius**2).sum()
    return n.astype("float32") / len(SEEDS)


def build(root=OUT):
    line = route()
    points = {k: records(root, k, line) for k in CASES}
    with rasterio.open(ROOT / "derived/elevation.tif") as dem:
        x0, y0, x1, y1 = dem.bounds
        assert dem.crs.to_epsg() == 3157
    step = RESOLUTION
    x = np.arange(x0 + step / 2, x1, step)
    y = np.arange(y1 - step / 2, y0, -step)
    raster = np.stack(np.meshgrid(x, y), axis=-1).reshape(-1, 2)
    # Equal spacing along the mapped line avoids making sharp bends denser in a zone's summary.
    s = (np.arange(580) + 0.5) * line.length / 580
    section = shp.get_coordinates(shp.line_interpolate_point(line, s))
    centres = np.vstack([section, raster])
    positions = pd.DataFrame(
        {
            "station_m": s,
            "x_m": section[:, 0],
            "y_m": section[:, 1],
            "zone": np.repeat(np.arange(1, 21), 29),
        }
    )
    all_xy = np.vstack([t[["x_m", "y_m"]].to_numpy() for t in points.values()])
    nearest = cKDTree(all_xy).query(centres)[0]
    tables = []
    fields = {}
    for radius in RADII:
        # The raster mask records coverage by a day-2 cohort. A wet or dry classification
        # should be read from the water fields, never inferred from this analytic mask.
        valid = nearest <= radius
        previous = None
        for day in DAYS:
            values = []
            for t in points.values():
                xy = t.loc[t[f"held_d{day}"], ["x_m", "y_m"]].to_numpy()
                baseline = np.zeros(len(centres), dtype="float32")
                baseline[valid] = count(xy, centres[valid], radius)
                values.append(baseline)
            frame = np.column_stack(values)
            if previous is not None and np.any(frame > previous):
                raise ValueError("A fixed disk gained continuous residents")
            previous = frame
            data = np.column_stack([frame, frame.min(axis=1), frame.max(axis=1)])
            keys = [*CASES, "minimum", "maximum"]
            tab = positions.assign(day=day, radius_m=radius, day2_support=valid[: len(s)])
            tab[keys] = data[: len(s)].astype(float)
            tables.append(tab)
            data[~valid] = MISSING
            for j, name in enumerate(keys):
                fields[bands(day, radius) + name] = data[len(s) :, j].reshape(len(y), len(x))
    table = pd.concat(tables, ignore_index=True)
    byzone = table.groupby(["day", "radius_m", "zone"], as_index=False).agg(
        mean_minimum=("minimum", "mean"),
        mean_maximum=("maximum", "mean"),
        mean_cell_main=("cell_main", "mean"),
        mean_linear_main=("linear_main", "mean"),
        support_fraction=("day2_support", "mean"),
        centres=("minimum", "size"),
    )
    byzone["rank"] = (
        byzone.groupby(["day", "radius_m"])
        .mean_minimum.rank(method="min", ascending=False)
        .where(byzone.mean_minimum > 0)
    )
    table.to_csv(root / "nearby_stations.csv", index=False)
    byzone.to_csv(root / "nearby_zones.csv", index=False)
    path = root / "Nearby.tif"
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        crs="EPSG:3157",
        width=len(x),
        height=len(y),
        count=len(fields),
        dtype="float32",
        transform=from_origin(x0, y1, step, step),
        nodata=MISSING,
        tiled=True,
        compress="DEFLATE",
        predictor=2,
    ) as f:
        f.update_tags(
            units="mean parcels per model release",
            support="Circular windows in projected metres. Windows overlap. Do not sum pixels.",
            scope="Previously mobile, continuously resting since day 2. Fixed open gravel, assumed supply. No grade estimate.",
            nodata_meaning="No eligible day 2 parcel nearby in any of the eight cases",
        )
        for i, (name, band) in enumerate(fields.items(), 1):
            f.write(band, i)
            f.set_band_description(i, name)
    with rasterio.open(path) as f:
        assert f.crs.to_epsg() == 3157 and list(f.descriptions) == list(fields)
        for i, band in enumerate(fields.values(), 1):
            np.testing.assert_array_equal(f.read(i), band)
    print(
        byzone[(byzone["rank"] <= 3) | byzone.zone.isin([5, 8, 18])].round(3).to_string(index=False)
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUT)
    build(parser.parse_args().output)
