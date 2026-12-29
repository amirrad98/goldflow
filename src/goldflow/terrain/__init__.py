"""Terrain derivatives, steepest descent drainage and centreline profiles."""

from pathlib import Path

import numpy as np
from scipy.ndimage import binary_erosion
from scipy.spatial import cKDTree

from goldflow.core.models import DrainageNetwork, StudyArea, TerrainModel

from .raster import align, load_dem
from .synthetic import synthetic

__all__ = [
    "align",
    "derivatives",
    "drainage",
    "load_dem",
    "profile",
    "read_network",
    "reconstruct",
    "synthetic",
]

# East clockwise to northeast, ESRI direction codes 1,2,...128.
_NEIGHBOURS = ((0, 1), (1, 1), (1, 0), (1, -1), (0, -1), (-1, -1), (-1, 0), (-1, 1))


def _d8(z):
    h, w = z.shape
    padded = np.pad(z, 1, constant_values=np.nan)
    valid = np.isfinite(z)
    # Sub-nanometre differences from interpolation are indistinguishable from flats.
    best = np.full_like(z, 1e-9)
    direction = np.where(valid, 0.0, np.nan)
    index = np.arange(z.size).reshape(z.shape)
    target = np.full(z.shape, -1)
    for bit, (i, j) in enumerate(_NEIGHBOURS):
        drop = (z - padded[1 + i : 1 + i + h, 1 + j : 1 + j + w]) / np.hypot(i, j)
        take = drop > best
        best[take] = drop[take]
        direction[take] = 2**bit
        target[take] = index[take] + i * w + j
    # Each link strictly drops in height, making descending elevation a topological sort.
    acc = np.where(valid, 1.0, np.nan).ravel()
    links = target.ravel()
    for cell in np.argsort(z.ravel())[::-1]:
        if (receiver := links[cell]) >= 0:
            acc[receiver] += acc[cell]
    return direction, acc.reshape(z.shape), target


def derivatives(terrain: TerrainModel) -> dict[str, np.ndarray]:
    """Return m/m slope, downhill azimuth (degrees), Laplacian and D8 quantities."""
    z = terrain.elevation.astype(float)
    step = terrain.resolution_m
    gy, gx = np.gradient(z, -step, step)
    slope = np.hypot(gx, gy)
    aspect = np.degrees(np.arctan2(-gx, -gy)) % 360
    aspect[slope == 0] = np.nan
    curvature = np.gradient(gx, step, axis=1) + np.gradient(gy, -step, axis=0)
    direction, acc, _ = _d8(z)
    result = {
        "slope": slope,
        "aspect": aspect,
        "curvature": curvature,
        "flow_direction": direction,
        "flow_accumulation": acc,
    }
    for array in result.values():
        array[~np.isfinite(z)] = np.nan
    return result


def drainage(terrain: TerrainModel) -> DrainageNetwork:
    """Extract the dominant D8 stem draining to an edge of the valid DEM."""
    z = terrain.elevation.astype(float)
    _, acc, links = _d8(z)
    mask = np.isfinite(z)
    outlets = mask & ~binary_erosion(mask, np.ones((3, 3))) & (links == -1)
    if not outlets.any() or np.max(acc[outlets]) < 2:
        raise ValueError(
            "No downhill D8 path to a DEM edge. Supply a hydrologically conditioned DEM."
        )
    cell = np.argmax(np.where(outlets, acc, -1))
    chain = [cell]
    h, w = z.shape
    while acc.flat[cell] > 1:
        row, col = divmod(cell, w)
        parents = [
            (row + i) * w + col + j
            for i, j in _NEIGHBOURS
            if 0 <= row + i < h and 0 <= col + j < w and links[row + i, col + j] == cell
        ]
        cell = max(parents, key=acc.flat.__getitem__)
        chain.append(cell)
    rows, cols = np.unravel_index(chain[::-1], z.shape)
    points = np.column_stack([terrain.x[cols], terrain.y[rows]])
    slope = -np.diff(z[rows, cols]) / np.linalg.norm(np.diff(points, axis=0), axis=1)
    downstream = np.arange(1, len(points))
    downstream[-1] = -1
    # One main stem, uniform provisional geometry. Calibrate before interpretation.
    return DrainageNetwork(
        points[:-1],
        points[1:],
        downstream,
        slope,
        np.full_like(slope, 8.0),
        np.full_like(slope, 0.035),
        np.ones_like(slope),
        np.zeros_like(slope),
    )


def profile(
    terrain: TerrainModel, network: DrainageNetwork, source: int = 0
) -> dict[str, np.ndarray]:
    """Sample nearest DEM elevations along one connected channel from source to outlet."""
    reaches = []
    while source != -1:
        if len(reaches) >= len(network.start) or not 0 <= source < len(network.start):
            raise ValueError("Invalid connectivity")
        reaches.append(source)
        source = network.downstream[source]
    if not reaches:
        raise ValueError("Select a valid reach")
    points = np.vstack((network.start[reaches], network.end[reaches[-1]]))
    x, y = points.T
    c = cKDTree(terrain.x[:, None]).query(x[:, None])[1]
    r = cKDTree(terrain.y[:, None]).query(y[:, None])[1]
    return {
        "distance_m": np.r_[0, network.length_m[reaches].cumsum()],
        "x": x,
        "y": y,
        "elevation_m": terrain.elevation[r, c],
    }


def reconstruct(
    path: Path, study_area: StudyArea | None = None, resolution_m: float | None = None
) -> tuple[TerrainModel, DrainageNetwork]:
    terrain = load_dem(path, study_area, resolution_m)
    return terrain, drainage(terrain)


def read_network(path: Path, terrain: TerrainModel, crs: str | None = None) -> DrainageNetwork:
    """Read calibrated reach geometry in the network.csv export format."""
    import pandas as pd
    from pyproj import Transformer

    from goldflow.hydrology import validate_network

    rows = pd.read_csv(path)
    required = [
        "reach",
        "x0",
        "y0",
        "x1",
        "y1",
        "downstream",
        "slope",
        "width_m",
        "manning_n",
        "discharge_fraction",
        "trap",
    ]
    if set(required) - set(rows) or not np.array_equal(rows.reach, np.arange(len(rows))):
        raise ValueError("Expected network.csv schema with consecutive reach indices from zero")
    if not np.isfinite(rows[required].to_numpy(dtype=float)).all() or (rows.downstream % 1).any():
        raise ValueError("Check nonfinite network values or non-integer downstream IDs")

    def positions(k):
        x, y = rows[f"x{k}"], rows[f"y{k}"]
        if crs and crs != terrain.crs:
            x, y = Transformer.from_crs(crs, terrain.crs, always_xy=True).transform(
                x.tolist(), y.tolist(), errcheck=True
            )
        margin = terrain.resolution_m / 2
        if (
            np.min(x) < terrain.x[0] - margin
            or np.max(x) > terrain.x[-1] + margin
            or np.min(y) < terrain.y[-1] - margin
            or np.max(y) > terrain.y[0] + margin
        ):
            raise ValueError("Network vertices outside terrain extent")
        return np.column_stack([x, y])

    net = DrainageNetwork(
        positions(0),
        positions(1),
        rows.downstream.to_numpy(dtype=int),
        *[rows[name].to_numpy(dtype=float) for name in required[6:]],
    )
    validate_network(net)
    return net
