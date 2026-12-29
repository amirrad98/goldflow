"""Attach a separate high-ground boundary at the crest and leave the study cells intact."""

import argparse
import hashlib
import json
import os
import sys
from itertools import pairwise
from pathlib import Path

for name in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[name] = "1"

import numpy as np
import pandas as pd
import rasterio
import shapely
from meshpy import triangle

from goldflow.cycles import load_experiment
from goldflow.hydrology import solve as normal_depth
from goldflow.terrain.footprint import triangle_means

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[1]
TEMP = STUDY / "tmp/boundary"
FLOW = STUDY / "tmp/survey_flow"
EXPORT = STUDY.parents[1] / "outputs/wingdam_surveys/flow"
sys.path.insert(0, str(STUDY))
from hydro2d.coupling import Corridor
from hydro2d.run import run

Q = 49.3
ELAPSED = 2160
# Existing vertex IDs on the June 2024 DEM corridor. Coordinates are EPSG:3157 metres.
FIRST, LAST = 113, 107
CORNERS = [[569544, 5877735], [569400, 5877735]]
SOURCES = ("elevation.tif", "daily.csv", "network.csv", "ground_returns.tif", "total_returns.tif")
SUPPORT = ("ground_area_fraction", "any_area_fraction", "tile_area_fraction")


def digest(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def baseline():
    records = json.loads((STUDY / "sources.json").read_text())["derived"]
    hashes = {d["file"]: d["sha256"] for d in records}
    for filename in SOURCES:
        if digest(STUDY / "derived" / filename) != hashes[filename]:
            raise ValueError(f"Check input {filename}")
    exp = load_experiment(STUDY / "cycles.yaml")
    peak = exp.days.loc[exp.days.q_m3_s.idxmax()]
    if peak.q_m3_s != Q or str(peak.date.date()) != "1939-05-16" or peak.flag:
        raise ValueError("Recheck crest date and discharge")
    path = FLOW / "mesh.npz"
    if not path.exists():
        path = EXPORT / "cells.npz"
    with np.load(path) as data:
        keys = "xy cells origin z r s lateral feed edge_i edge_j zref unit length"
        mesh = {k: data[k] for k in (*keys.split(), *SUPPORT)}
    if len(mesh["cells"]) != 45018:
        raise ValueError("Require the study mesh at the original resolution")
    return exp, mesh


def exterior(cells):
    """Original counterclockwise boundary ring from unpaired triangle edges."""
    edges = np.stack((cells, np.roll(cells, -1, axis=1)), axis=2).reshape(-1, 2)
    _, ii, counts = np.unique(np.sort(edges, axis=1), axis=0, return_index=True, return_counts=True)
    if counts.max() > 2:
        raise ValueError("Nonmanifold mesh")
    boundary = edges[ii[counts == 1]]
    next_vert = dict(boundary)
    ring = [FIRST]
    for _ in range(len(boundary) - 1):
        ring.append(next_vert[ring[-1]])
    if next_vert[ring[-1]] != FIRST or len(set(ring)) != len(boundary):
        raise ValueError("Expected a single closed external ring")
    return np.asarray(ring)


def extension(base, area=40):
    xy, cells, origin = base["xy"], base["cells"], base["origin"]
    ring = exterior(cells)
    chain = ring[: np.flatnonzero(ring == LAST).item() + 1]
    if len(chain) != 20:
        raise ValueError("Check the surveyed bend and mesh vertex IDs")
    outside = np.vstack((xy[LAST], np.array(CORNERS) - origin, xy[FIRST]))
    extra = np.vstack(
        [
            np.linspace(a, b, 1 + int(np.ceil(np.linalg.norm(b - a) / 11)))[1:]
            for a, b in pairwise(outside)
        ]
    )[:-1]
    rim = np.vstack((xy[chain], extra))
    patch = shapely.Polygon(rim)
    original = shapely.Polygon(xy[ring])
    if not patch.is_valid or original.intersection(patch).area != 0:
        raise ValueError("Overlapping or invalid new domain")
    info = triangle.MeshInfo()
    info.set_points(rim)
    info.set_facets([(j, (j + 1) % len(rim)) for j in range(len(rim))])
    local = triangle.build(info, max_volume=area, min_angle=29, allow_boundary_steiner=False)
    points = np.asarray(local.points)
    np.testing.assert_array_equal(points[: len(rim)], rim)
    new_xy = np.vstack((xy, points[len(chain) :]))
    mapping = np.r_[chain, np.arange(len(xy), len(new_xy))]
    added = mapping[np.asarray(local.elements)]
    new_cells = np.vstack((cells, added))
    new_ring = exterior(new_cells)
    new_polygon = shapely.Polygon(new_xy[new_ring])
    triangles = new_xy[added]
    area_m2 = np.linalg.det(triangles[:, 1:] - triangles[:, :1]) / 2
    if (area_m2 <= 0).any() or not new_polygon.is_valid:
        raise ValueError("Unexpected patch orientation or exterior")
    np.testing.assert_allclose(area_m2.sum(), patch.area, rtol=1e-10)
    np.testing.assert_allclose(new_polygon.area, original.area + patch.area, rtol=1e-10)
    if np.intersect1d(chain[1:-1], new_ring).size:
        raise ValueError("Unstitched interface")
    with rasterio.open(STUDY / "derived/elevation.tif") as src:
        if src.crs.to_epsg() != 3157 or src.res != (1, 1):
            raise ValueError("Require the original projected metre DEM")
        dem = src.read(1, masked=True)
        z = triangle_means(triangles + origin, src.transform, [dem])[:, 0]
        transform = src.transform
    masks = []
    for name in ("ground_returns.tif", "total_returns.tif"):
        with rasterio.open(STUDY / "derived" / name) as src:
            if src.crs.to_epsg() != 3157 or src.transform != transform or src.shape != dem.shape:
                raise ValueError(f"Check alignment of {name}")
            masks.append(src.read(1, masked=True))
    ground, returns = masks
    if np.ma.any(returns < ground) or not np.array_equal(ground.mask, returns.mask):
        raise ValueError("Check the coverage of LiDAR counts")
    support = triangle_means(
        triangles + origin,
        transform,
        [(ground > 0).filled(False), (returns > 0).filled(False), ~np.ma.getmaskarray(ground)],
    ).clip(0, 1)
    net = pd.read_csv(STUDY / "derived/network.csv")
    p = np.vstack((net[["x0", "y0"]].to_numpy(), net[["x1", "y1"]].to_numpy()[-1]))
    line = shapely.LineString(p)
    centres = triangles.mean(axis=1) + origin
    s = shapely.line_locate_point(line, shapely.points(centres))
    distances = np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]
    r = np.searchsorted(distances, s, side="right") - 1
    zref = np.interp(s, distances, np.r_[net.smoothed_z0_m, net.smoothed_z1_m.iloc[-1]])
    lateral = ((centres - p[r]) * base["unit"][r, ::-1] * [-1, 1]).sum(axis=1)
    result = dict(base, xy=new_xy, cells=new_cells)
    for k, val in {"z": z, "s": s, "r": r, "lateral": lateral, "zref": zref}.items():
        result[k] = np.r_[base[k], val]
    for k, val in zip(SUPPORT, support.T, strict=True):
        result[k] = np.r_[base[k], val]
    for k in ("xy", "cells", "z", "s", "r", "lateral", "zref", "feed", "edge_i", "edge_j"):
        np.testing.assert_array_equal(result[k][: len(base[k])], base[k])
    print(
        "Added", len(added), "cells over", round(patch.area, 3), "m². Elevations", z.min(), z.max()
    )
    return result


def dry_start(mesh, n_original, exp):
    """Alter only the initial stage on new cells. The solver always uses cut = 0."""
    h0 = normal_depth(exp.network, Q).depth_m[mesh["r"][n_original:]]
    zref = mesh["zref"].copy()
    # domain_for uses max(zref + h0 - z, 0) and velocity times depth.
    zref[n_original:] = mesh["z"][n_original:] - h0 - 1
    return dict(mesh, zref=zref)


def solve(case):
    TEMP.mkdir(exist_ok=True, parents=True)
    exp, base = baseline()
    mesh = base if case == "control" else extension(base)
    if case == "dry":
        mesh = dry_start(mesh, len(base["cells"]), exp)
    stem = TEMP / case
    archive = stem.with_suffix(".npz")
    if archive.exists():
        with np.load(archive) as data:
            if (
                data["mesh"] != Corridor(mesh).digest
                or data["q"] != Q
                or data["alg"] != "DE1"
                or data["cut"] != 0
                or not stem.with_suffix(".csv").exists()
            ):
                raise ValueError("Cached solve settings changed")
            np.testing.assert_allclose(data["z"], mesh["z"], rtol=0, atol=1e-10)
        return
    run(mesh, exp, Q, 0, "DE1", 1, ELAPSED, 120, stem, check=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["control", "wide", "dry"])
    solve(parser.parse_args().case)
