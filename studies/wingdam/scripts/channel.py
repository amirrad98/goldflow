"""Extract an estimated, single-thread channel within the provincial stream corridor."""

from __future__ import annotations

import json

import numpy as np
import pandas as pd
import rasterio
from lidar import DERIVED, TMP, TRANSFORM, N, W
from rasterio.features import rasterize
from scipy.ndimage import (
    distance_transform_edt,
    gaussian_filter,
    gaussian_filter1d,
    map_coordinates,
    median_filter,
    minimum_filter,
)
from shapely import get_parts, union_all
from shapely.geometry import LineString, Point, shape
from shapely.ops import linemerge


def read(name):
    with rasterio.open(DERIVED / f"{name}.tif") as ds:
        return ds.read(1, masked=True).astype(float).filled(np.nan)


def features(name):
    return json.loads((DERIVED / f"{name}.json").read_text())["features"]


def sample(a, xy):
    return map_coordinates(
        a,
        np.array([N - xy[..., 1] - 0.5, xy[..., 0] - W - 0.5]),
        order=1,
        mode="constant",
        cval=np.nan,
    )


def xy(line, distances):
    return np.array([line.interpolate(float(m)).coords[0] for m in distances])


def route(z, returns, ref):
    from skimage.graph import route_through_array

    # Scoring is a heuristic. An open, low, flat corridor is preferred. Closed depressions
    # can be crossed, and high banks, forest and the parallel highway receive high cost.
    footprint = rasterize([(ref, 1)], out_shape=z.shape, transform=TRANSFORM, dtype="uint8")
    distance = distance_transform_edt(footprint == 0)
    good = np.isfinite(z) & np.isfinite(returns) & (distance <= 45)
    zf = gaussian_filter(np.nan_to_num(z, nan=1300), 1.0)
    low = minimum_filter(zf, size=31)
    grade = np.hypot(*np.gradient(zf))
    density = gaussian_filter(np.nan_to_num(returns, nan=100.0), 2.5)
    cost = (
        1
        + np.minimum((np.maximum(0, zf - low - 0.18) / 0.28) ** 2, 100)
        + np.minimum(grade * 10, 10)
        + np.minimum(density / 35, 3)
        + (distance / 22) ** 2
    )
    cost[~good] = np.inf

    # Find a valley-floor terminal near each planned FWA section, away from tile edges.
    def terminal(m):
        c = ref.interpolate(m)
        row, col = round(N - c.y - 0.5), round(c.x - W - 0.5)
        y, x = np.mgrid[row - 20 : row + 21, col - 20 : col + 21]
        penalties = cost[y, x] + ((x - col) ** 2 + (y - row) ** 2) / 140
        idx = np.argmin(penalties)
        return (y.flat[idx], x.flat[idx])

    path, _weight = route_through_array(
        cost, terminal(50), terminal(ref.length - 65), fully_connected=True, geometric=True
    )
    row, col = np.array(path).T
    raw = np.c_[W + col + 0.5, N - row - 0.5]
    smoothed = gaussian_filter1d(raw, 3, axis=0, mode="nearest")
    return LineString(smoothed)


def transects(line, z, returns, water):
    # Cross sections every ~5 m with samples at 0.5 m spacing. A width is the
    # connected low interval around the centre, measured below a relative stage.
    s = np.linspace(0, line.length, round(line.length / 5) + 1)
    c = xy(line, s)
    tangent = np.gradient(gaussian_filter1d(c, 1.6, axis=0), axis=0)
    normal = tangent[:, ::-1] * np.array([1, -1]) / np.linalg.norm(tangent, axis=1)[:, None]
    w = np.arange(-45, 45.01, 0.5)
    profiles = c[:, None, :] + normal[:, None, :] * w[None, :, None]
    zz = sample(z, profiles)
    zz = median_filter(zz, size=(1, 3))
    assert np.isfinite(zz[:, abs(w) < 15]).all()
    counts = sample(returns, profiles)
    base = np.nanpercentile(zz[:, abs(w) <= 5], 20, axis=1)
    i = len(w) // 2

    def span(value):
        ok = zz <= base[:, None] + value
        first = np.argmax(~ok[:, i:], axis=1)
        last = np.argmax(~ok[:, i::-1], axis=1)
        return np.where((first == 0) | (last == 0), np.nan, (first + last - 1) * 0.5)

    mapped = []
    for p, ends in zip(c, profiles):
        section = LineString([ends[0], ends[-1]])
        lengths = [
            g.length for g in get_parts(water.intersection(section)) if g.distance(Point(*p)) < 0.1
        ]
        mapped.append(max(lengths, default=np.nan))
    df = pd.DataFrame(
        {
            "s_m": s,
            "x": c[:, 0],
            "y": c[:, 1],
            "lidar_center_m": zz[:, i],
            "low_m": base,
            "center_returns_m2": np.nanmedian(counts[:, abs(w) <= 3], axis=1),
            "flank_returns_m2": np.nanmedian(counts[:, (abs(w) >= 20) & (abs(w) <= 30)], axis=1),
            "fwa_width_m": mapped,
        }
    )
    for level in [0.2, 0.35, 0.5, 0.75, 1.0, 1.5]:
        df[f"span_{level:g}m"] = span(level)
    return df


def prepare():
    z = read("elevation")
    returns = read("total_returns")
    segments = [
        shape(i["geometry"])
        for i in features("fwa")
        if i["properties"]["BLUE_LINE_KEY"] == 356362152
    ]
    ref = linemerge(segments)
    assert ref.geom_type == "LineString" and ref.coords[0][0] < ref.coords[-1][0]
    ref = ref.reverse()
    water = union_all([shape(i["geometry"]) for i in features("fwarivers")])
    line = route(z, returns, ref)
    assert line.is_simple
    np.savetxt(TMP / "line.csv", line.coords, delimiter=",")
    sections = transects(line, z, returns, water)
    sections["offset_fwa_m"] = [ref.distance(Point(x, y)) for x, y in zip(sections.x, sections.y)]
    gauge = json.loads((DERIVED / "gauge.json").read_text())
    p = Point(gauge["x"], gauge["y"])
    print(
        "Line length, gauge m from FWA and routed, gauge chainage",
        line.length,
        ref.distance(p),
        line.distance(p),
        line.project(p),
    )
    print(sections.iloc[:, 3:].describe().T.round(2).to_string())
    sections.to_csv(DERIVED / "cross_sections.csv", index=False)
    return line, sections


def network(sections, span_m=0.35, sigma_m=30):
    """Straight reaches of roughly 15 m each. Slopes conserve the smoothed fall."""
    s = sections.s_m.to_numpy()
    raw = sections.low_m.to_numpy()
    sigma = sigma_m / np.median(np.diff(s))
    k = int(np.ceil(4 * sigma))
    ext = np.pad(raw, k, mode="reflect", reflect_type="odd")
    smooth = gaussian_filter1d(ext, sigma)[k:-k]
    idx = np.arange(0, len(sections), 3)
    assert idx[-1] == len(sections) - 1
    xy = sections[["x", "y"]].to_numpy()[idx]
    lengths = np.linalg.norm(np.diff(xy, axis=0), axis=1)
    slopes = -np.diff(smooth[idx]) / lengths
    assert np.all(slopes > 0)
    width = sections[f"span_{span_m:g}m"].interpolate(limit=2, limit_direction="both")
    width = width.rolling(7, min_periods=1, center=True).median()
    width = np.interp((s[idx][1:] + s[idx][:-1]) / 2, s, width)
    reach = np.arange(len(lengths))
    down = reach + 1
    down[-1] = -1
    return pd.DataFrame(
        {
            "reach": reach,
            "x0": xy[:-1, 0],
            "y0": xy[:-1, 1],
            "x1": xy[1:, 0],
            "y1": xy[1:, 1],
            "length_m": lengths,
            "downstream": down,
            "slope": slopes,
            "width_m": width,
            "manning_n": 0.045,
            "discharge_fraction": 1.0,
            "trap": 0.0,
            "station_start_m": np.r_[0.0, lengths.cumsum()[:-1]],
            "station_end_m": lengths.cumsum(),
            "smoothed_z0_m": smooth[idx][:-1],
            "smoothed_z1_m": smooth[idx][1:],
        }
    )


if __name__ == "__main__":
    TMP.mkdir(exist_ok=True)
    _, sections = prepare()
    network(sections).to_csv(DERIVED / "network.csv", index=False)
