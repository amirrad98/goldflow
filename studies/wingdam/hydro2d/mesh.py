"""A corridor mesh built entirely from the existing projected centreline and LiDAR DEM."""

from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.features import rasterize
from scipy.ndimage import distance_transform_edt, map_coordinates
from shapely import LineString, box, line_locate_point, points

ROOT = Path(__file__).resolve().parents[1]


def build(area=8.0, half_width=85.0):
    # Archived flow fields and station checks do not require the mesh generator.
    from meshpy import triangle

    rows = pd.read_csv(ROOT / "derived/network.csv")
    p = np.vstack([rows[["x0", "y0"]].to_numpy(), rows[["x1", "y1"]].to_numpy()[-1]])
    vec = np.diff(p, axis=0)
    lengths = np.linalg.norm(vec, axis=1)
    unit = vec / lengths[:, None]
    edges = np.r_[0, np.cumsum(lengths)]
    line = LineString(p)
    inlet = p[0] - 25 * unit[0]
    outlet = p[-1] + 16 * unit[-1]
    extended = LineString(np.vstack((inlet, p, outlet)))
    corridor = extended.buffer(half_width, cap_style="flat")
    with rasterio.open(ROOT / "derived/elevation.tif") as ds:
        z = ds.read(1, masked=True).filled(np.nan)
        left, bottom, right, top = ds.bounds
        dt = distance_transform_edt(
            rasterize([(extended, 1)], out_shape=z.shape, transform=ds.transform) == 0
        )
        if not ds.crs.to_epsg() == 3157 or ds.res != (1.0, 1.0):
            raise ValueError("Expected one metre grid in EPSG:3157")
    # Trim only the outer corridor where the raster ends, leaving the channel intact.
    poly = corridor.intersection(box(left + 1, bottom + 1, right - 1, top - 1)).simplify(2.0)
    if poly.geom_type != "Polygon" or len(poly.interiors):
        raise ValueError("Expected one continuous corridor")
    ring = np.array(poly.exterior.coords)[:-1]
    origin = np.array([left, bottom])
    info = triangle.MeshInfo()
    info.set_points(ring - origin)
    info.set_facets([(i, (i + 1) % len(ring)) for i in range(len(ring))])

    def refine(vertices, size):
        if size <= area:
            return False
        x, y = np.mean(vertices, axis=0)
        distance = dt[int(top - bottom - y), int(x)]
        return size > area * (1 if distance < 25 else 3 if distance < 55 else 10)

    mesh = triangle.build(info, refinement_func=refine, max_volume=10 * area, min_angle=29.0)
    xy = np.asarray(mesh.points)
    cells = np.asarray(mesh.elements)
    v = xy[cells]
    center = v.mean(axis=1) + origin
    s = line_locate_point(line, points(center))
    r = np.minimum(np.searchsorted(edges, s, side="right") - 1, len(rows) - 1)
    before = s == 0
    after = s >= edges[-1] - 1e-5
    s[before] = (center[before] - p[0]) @ unit[0]
    s[after] = edges[-1] + (center[after] - p[-1]) @ unit[-1]
    # End-centred strips are the only forced/open boundaries.
    lateral = ((center - p[r]) * unit[r, ::-1] * [-1, 1]).sum(axis=1)
    end_dist = (v + origin - outlet) @ unit[-1]
    out_nodes = np.abs(end_dist) < 1e-4
    out_edges = out_nodes[:, [1, 2, 0]] & out_nodes[:, [2, 0, 1]]
    out_i, out_j = np.nonzero(out_edges)
    if len(out_i) < 3:
        raise ValueError("Lost outlet during triangulation")
    # Sample a 1m DEM at cell centroids, avoiding transformation of water elevation to bathymetry.
    zc = map_coordinates(
        z,
        [top - center[:, 1] - 0.5, center[:, 0] - left - 0.5],
        order=1,
        mode="constant",
        cval=np.nan,
    ).astype(float)
    if not np.isfinite(zc).all():
        raise ValueError("Missing terrain on mesh")
    zref = np.interp(s, edges, np.r_[rows.smoothed_z0_m, rows.smoothed_z1_m.iloc[-1]])
    zref[before] -= s[before] * rows.slope.iloc[0]
    zref[after] -= (s[after] - edges[-1]) * rows.slope.iloc[-1]
    feed = np.flatnonzero((s < -13) & (zc < zref + 0.25) & (np.abs(lateral) < 20))
    if len(feed) < 3:
        raise ValueError("Need more than two cells in the inlet")
    return {
        "xy": xy,
        "cells": cells,
        "origin": origin,
        "z": zc,
        "r": r,
        "s": s,
        "lateral": lateral,
        "feed": feed,
        "edge_i": out_i,
        "edge_j": out_j,
        "zref": zref,
        "unit": unit,
        "outlet_z": rows.smoothed_z1_m.iloc[-1] - 16 * rows.slope.iloc[-1],
        "length": edges[-1],
        "area_bound": area,
        "half_width": half_width,
    }


if __name__ == "__main__":
    import sys

    a = float(sys.argv[1])
    m = build(a)
    v = m["xy"][m["cells"]]
    lengths = np.linalg.norm(v - np.roll(v, 1, axis=1), axis=2)
    area = np.abs(np.linalg.det(v[:, 1:] - v[:, 0:1])) / 2
    radius = 2 * area / lengths.sum(axis=1)
    print(
        "Triangles",
        len(v),
        "area",
        np.percentile(area, [0, 1, 50, 100]),
        "radius",
        np.percentile(radius, [0, 1, 50, 100]),
    )
    print(
        "outlet edges",
        len(m["edge_i"]),
        "feed",
        len(m["feed"]),
        "range",
        m["s"].min(),
        m["s"].max(),
    )
    np.savez_compressed(ROOT / f"tmp/flow2d/mesh{a:g}.npz", **m)
