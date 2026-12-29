"""Bounded, metric north-up grids for hydrology and overlay analysis."""

import hashlib
from pathlib import Path

import numpy as np
import rasterio
from rasterio.features import geometry_mask
from rasterio.transform import from_origin
from rasterio.warp import (
    Resampling,
    calculate_default_transform,
    reproject,
    transform,
    transform_bounds,
)

from goldflow.core.models import StudyArea, TerrainModel
from goldflow.data import metric, utm


def _shape(w, s, e, n, step):
    cols, rows = int(np.ceil((e - w) / step - 1e-8)), int(np.ceil((n - s) / step - 1e-8))
    if cols < 2 or rows < 2 or cols * rows > 4_000_000:
        raise ValueError(
            "Check AOI overlap or resolution. Require at least 2×2, at most 4 million pixels"
        )
    return rows, cols


def lidar_dem(path: Path, cache: Path, resolution_m: float) -> Path:
    """Build a small local ground DEM from classified LAS/LAZ data."""
    import laspy
    from scipy.interpolate import LinearNDInterpolator

    key = hashlib.sha256(
        repr((path.resolve(), path.stat().st_mtime_ns, resolution_m)).encode()
    ).hexdigest()[:24]
    target = cache / f"ground-{key}.tif"
    if target.is_file():
        return target
    with laspy.open(path) as f:
        if f.header.point_count > 2_000_000:
            raise ValueError("Pre-tile large point clouds (max 2 million points)")
        crs = metric(f.header.parse_crs())
        cloud = f.read()
    ground = cloud.xyz[np.asarray(cloud.classification) == 2]
    if len(ground) < 3:
        raise ValueError("Missing ground classification 2 for TIN")
    w, s = ground[:, :2].min(axis=0)
    e, n = ground[:, :2].max(axis=0)
    rows, cols = _shape(w, s, e, n, resolution_m)
    xx, yy = np.meshgrid(
        w + (np.arange(cols) + 0.5) * resolution_m, n - (np.arange(rows) + 0.5) * resolution_m
    )
    z = LinearNDInterpolator(ground[:, :2], ground[:, 2])(xx, yy)
    cache.mkdir(exist_ok=True, parents=True)
    with rasterio.open(
        target,
        "w",
        driver="GTiff",
        width=cols,
        height=rows,
        crs=crs,
        count=1,
        transform=from_origin(w, n, resolution_m, resolution_m),
        dtype="float64",
        nodata=np.nan,
    ) as dst:
        dst.write(z, 1)
    return target


def align(path: Path, grid: TerrainModel, *, categorical: bool = False) -> np.ndarray:
    """Reproject band one to the exact supplied grid, preserving its valid footprint."""
    step = grid.resolution_m
    target = np.empty_like(grid.elevation, dtype=float)
    with rasterio.open(path) as src:
        if not src.crs:
            raise ValueError("Missing source CRS")
        reproject(
            rasterio.band(src, 1),
            target,
            dst_transform=from_origin(grid.x[0] - step / 2, grid.y[0] + step / 2, step, step),
            dst_crs=grid.crs,
            dst_nodata=np.nan,
            resampling=Resampling.nearest if categorical else Resampling.bilinear,
        )
        target = target * src.scales[0] + src.offsets[0]
    target[~np.isfinite(grid.elevation)] = np.nan
    return target


def load_dem(
    path: Path, study_area: StudyArea | None = None, resolution_m: float | None = None
) -> TerrainModel:
    with rasterio.open(path) as src:
        if not src.crs:
            raise ValueError("Missing elevation CRS")
        if src.units[0] and src.units[0].lower() not in {"m", "meters", "metres", "meter", "metre"}:
            raise ValueError("Convert elevation band to metres before import")
        if study_area:
            target = metric(study_area.crs)
        elif src.crs.is_projected and src.crs.linear_units_factor[1] == 1:
            target = metric(src.crs)
        else:
            x, y = src.xy(src.height // 2, src.width // 2)
            lons, lats = transform(src.crs, 4326, [x], [y])
            target = utm(lons[0], lats[0])
        w, s, e, n = transform_bounds(src.crs, target, *src.bounds)
        if study_area:
            a, b, c, d = study_area.geometry.bounds
            w, s, e, n = max(w, a), max(s, b), min(e, c), min(n, d)
        step = resolution_m
        if step is None:
            step = calculate_default_transform(src.crs, target, src.width, src.height, *src.bounds)[
                0
            ].a
    rows, cols = _shape(w, s, e, n, step)
    z = np.zeros((rows, cols))
    if study_area:
        mask = geometry_mask([study_area.geometry], z.shape, from_origin(w, n, step, step))
        z[mask] = np.nan
    grid = TerrainModel(
        w + (np.arange(cols) + 0.5) * step, n - (np.arange(rows) + 0.5) * step, z, target, step
    )
    grid.elevation = align(path, grid)
    if np.count_nonzero(np.isfinite(grid.elevation)) < 2:
        raise ValueError("No valid elevation coverage")
    return grid
