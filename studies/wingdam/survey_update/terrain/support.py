"""Measure near-infrared return character along the creek. No conversion to depth."""

import json
import sys

import numpy as np
import pandas as pd
import rasterio
from catalog import HERE, STUDY
from scipy.ndimage import uniform_filter1d
from scipy.spatial import cKDTree

sys.path.insert(0, str(STUDY))
from hydro2d.wet_widths import transects

TMP = STUDY / "tmp/fielddata"
DATA = STUDY / "derived"


def ground_profiles():
    """Assign each ground-class return to the nearest of the 580 transect centres."""
    table, xy, normals, _ = transects()
    centres = cKDTree(xy)
    arrays = []
    counts = []
    for name in ("1_3_4", "3_1_2"):
        with np.load(TMP / f"returns_{name}.npz") as f:
            n = f["counts"]
            m = json.loads((DATA / ("laz_" + name + ".json")).read_text())
            counts.append(
                {
                    "tile": name,
                    "whole_tile_points": m["points"],
                    "sensor": "Riegl-VQ1560II",
                    "corridor_class1": n[1],
                    "corridor_class2": n[2],
                    "corridor_noise": n[7],
                    "corridor_high_angle": n[12],
                    "other": n.sum() - n[[1, 2, 7, 12]].sum(),
                }
            )
            use = f["cls"] == 2
            arrays.append(pd.DataFrame({k: f[k][use] for k in f if k not in {"counts", "cls"}}))
    raw = pd.concat(arrays, ignore_index=True)
    pd.DataFrame(counts).to_csv(HERE / "instrument.csv", index=False)
    with rasterio.open(DATA / "ground_returns.tif") as ds:
        grid = ds.read(1, masked=True)
        observed = np.zeros(grid.shape, dtype=np.uint32)
        np.add.at(observed, (raw.row, raw.col), 1)
        valid = (observed > 0) & ~np.ma.getmaskarray(grid)
        np.testing.assert_array_equal(observed[valid], grid.data[valid])
    pos = raw[["x", "y"]].to_numpy()
    _, sec = centres.query(pos)
    relative = pos - xy[sec]
    across = (relative * normals[sec]).sum(axis=1)
    along = (relative * normals[sec, ::-1] * [-1, 1]).sum(axis=1)
    raw["section"] = sec
    raw["station_m"] = table.station_m.to_numpy()[sec]
    raw["elevation_rel_m"] = raw.z - pd.read_csv(DATA / "cross_sections.csv").low_m.to_numpy()[sec]
    raw["zone"] = np.clip(1 + (20 * raw.station_m / table.station_m.max()).astype(int), 1, 20)
    raw["offset_m"] = np.floor(across).astype(int) + 0.5
    raw = raw.loc[(abs(across) < 25) & (abs(along) <= 3.0)].copy()
    raw["band"] = pd.cut(
        raw.offset_m.abs(), bins=[0, 4, 9, 15, 25], labels=["0–4", "4–9", "9–15", "15–25"]
    )
    raw["near_nadir"] = abs(raw.angle) <= 10
    raw["high_angle"] = abs(raw.angle) > 20
    flights = raw.groupby(["zone", "band", "flight"], observed=True).agg(
        returns=("z", "size"),
        single_fraction=("single", "mean"),
        intensity_dn=("intensity", "median"),
        scan_angle_deg=("angle", "median"),
        above_low_profile_m=("elevation_rel_m", "median"),
    )
    flights.to_csv(HERE / "strips.csv", float_format="%.8g")
    summary = raw.groupby(["zone", "band"], observed=True).agg(
        returns=("z", "size"),
        single_fraction=("single", "mean"),
        intensity_dn=("intensity", "median"),
        near_nadir_fraction=("near_nadir", "mean"),
        steep_fraction=("high_angle", "mean"),
        above_low_profile_m=("elevation_rel_m", "median"),
    )
    summary.to_csv(HERE / "bands.csv", float_format="%.8g")
    print(summary.loc[[8, 18]].round(3))
    b = raw.groupby(["section", "offset_m"]).agg(
        n=("z", "size"),
        single=("single", "sum"),
        z_m=("z", "median"),
        intensity_dn=("intensity", "median"),
        relative_m=("elevation_rel_m", "median"),
    )
    b.to_csv(HERE / "profile_bins.csv", float_format="%.7f")
    return b


def widths(b):
    table, *_ = transects()
    out = table[["station_m", "x", "y", "span_0.35m"]].copy()
    z = pd.read_csv(DATA / "cross_sections.csv").low_m.to_numpy()
    out["datum_m"] = z
    # Centre-connected runs of cells with mostly single echoes near the low profile.
    n = b.n.unstack().reindex(index=table.index, columns=np.arange(-24.5, 25.0)).fillna(0)

    def smooth(a):
        return uniform_filter1d(a.astype(float), size=3, axis=1, mode="constant")

    singles = smooth(b.single.unstack().reindex_like(n).fillna(0))
    frac = singles / np.maximum(smooth(n), 1e-5)
    median = b.z_m.unstack().reindex_like(n).to_numpy() - z[:, None]
    for target in (0.5, 0.75, 0.9):
        for relief in (0.2, 0.35):
            valid = (frac >= target - 1e-9) & (median <= relief) & (median >= -0.35)
            left = np.cumprod(valid[:, 24::-1], axis=1).sum(axis=1)
            right = np.cumprod(valid[:, 25:], axis=1).sum(axis=1)
            span = left + right
            out[f"low_single_{target:g}_{relief:g}_m"] = span
    out.to_csv(HERE / "single_strips.csv", index=False, float_format="%.9g")
    for zone in (8, 18):
        r = (zone - 1) * out.station_m.max() / 20
        group = out[out.station_m.between(r, r + out.station_m.max() / 20)]
        print(zone, group.filter(like="low_single").median().tolist())


if __name__ == "__main__":
    if "--offline" in sys.argv:
        bins = pd.read_csv(HERE / "profile_bins.csv", index_col=["section", "offset_m"])
    else:
        bins = ground_profiles()
    widths(bins)
