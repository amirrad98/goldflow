"""Small-area provider registry. All user AOI geometries enter in WGS84 lon/lat."""

import hashlib
import json
import math
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Protocol

import numpy as np
import rasterio
from pyproj import CRS, Transformer
from rasterio.merge import merge
from shapely import segmentize, transform
from shapely.geometry import Point, box, shape
from shapely.ops import unary_union

from goldflow.core.config import Area, Elevation
from goldflow.core.models import DatasetMetadata, StudyArea


def metric(crs) -> str:
    definition = CRS.from_user_input(crs)
    if not definition.is_projected or any(
        a.unit_conversion_factor != 1 for a in definition.axis_info[:2]
    ):
        raise ValueError("Use a projected horizontal CRS with metre units")
    return definition.to_string()


def utm(lon: float, lat: float) -> str:
    if not -80 <= lat <= 84:
        raise ValueError("Choose an explicit metric CRS outside UTM latitudes")
    return f"EPSG:{(32600 if lat >= 0 else 32700) + min(60, 1 + math.floor((lon + 180) / 6))}"


def _project(g, src, dst):
    transformer = Transformer.from_crs(src, dst, always_xy=True)

    def project(xy):
        x, y = transformer.transform(xy[:, 0].tolist(), xy[:, 1].tolist(), errcheck=True)
        return np.column_stack([x, y])

    return transform(g, project)


def study_area(area: Area) -> StudyArea | None:
    if area.polygon_file:
        doc = json.loads(area.polygon_file.read_text())
        polygons = [shape(f.get("geometry", f)) for f in doc.get("features", [doc])]
        g = unary_union(polygons)
        if g.geom_type not in ("Polygon", "MultiPolygon") or not g.is_valid or g.is_empty:
            raise ValueError("Expected valid WGS84 polygon geometry")
    elif area.bounding_box:
        g = box(*area.bounding_box)
    elif area.center_coordinates:
        g = Point(*area.center_coordinates)
    else:
        return None
    w, s, e, n = g.bounds
    if not (-180 <= w <= e <= 180 and -90 <= s <= n <= 90) or e - w > 180:
        raise ValueError("Use local WGS84 geometry away from the antimeridian")
    target = (
        utm(g.centroid.x, g.centroid.y) if area.target_crs == "auto" else metric(area.target_crs)
    )
    projected = _project(segmentize(g, 0.05), 4326, target)
    if area.radius_m:
        projected = projected.buffer(area.radius_m)
    if not projected.is_valid or projected.is_empty:
        raise ValueError("AOI cannot be transformed into target projection")
    return StudyArea(projected, target, area.name)


class Provider(Protocol):
    def __call__(
        self, aoi: StudyArea | None, settings: Elevation, cache: Path
    ) -> tuple[Path, DatasetMetadata]: ...


def local(aoi: StudyArea | None, settings: Elevation, cache: Path) -> tuple[Path, DatasetMetadata]:
    path = settings.local_file
    if not path or not path.is_file():
        raise FileNotFoundError(f"Missing local DEM: {path}")
    meta = DatasetMetadata(str(path), settings.licence, "m", None, "local input", [])
    if path.suffix.lower() in {".las", ".laz"}:
        from goldflow.terrain.raster import lidar_dem

        step = settings.resolution_m or 2.0
        path = lidar_dem(path, cache, step)
        meta.history.append("Ground class 2, linear TIN interpolation inside convex hull")
        meta.resolution_m = step
    else:
        with rasterio.open(path) as src:
            if src.crs and src.crs.is_projected:
                meta.resolution_m = src.res[0] * src.crs.linear_units_factor[1]
    return path, meta


def _tile(lon: int, lat: int) -> str:
    ns = "N" if lat >= 0 else "S"
    ew = "E" if lon >= 0 else "W"
    tile = f"Copernicus_DSM_COG_10_{ns}{abs(lat):02d}_00_{ew}{abs(lon):03d}_00_DEM"
    return f"https://copernicus-dem-30m.s3.amazonaws.com/{tile}/{tile}.tif"


def _window(urls: list[str], bounds: tuple, path: Path):
    with (
        rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", GDAL_HTTP_TIMEOUT="30"),
        ExitStack() as stack,
    ):
        sources = [stack.enter_context(rasterio.open(url)) for url in urls]
        grid, affine = merge(
            sources, bounds=bounds, nodata=float("nan"), dtype="float32", target_aligned_pixels=True
        )
        with rasterio.open(
            path,
            "w",
            driver="GTiff",
            width=grid.shape[2],
            height=grid.shape[1],
            crs=sources[0].crs,
            count=1,
            dtype="float32",
            transform=affine,
            nodata=float("nan"),
        ) as dst:
            dst.write(grid)


def copernicus(
    aoi: StudyArea | None, settings: Elevation, cache: Path
) -> tuple[Path, DatasetMetadata]:
    if not aoi or settings.local_file:
        raise ValueError("Copernicus needs an AOI without a local file")
    w, s, e, n = _project(aoi.geometry, aoi.crs, 4326).bounds
    if e - w > 0.2 or n - s > 0.2 or not (-180 <= w < e <= 180 and -90 <= s < n <= 90):
        raise ValueError("Copernicus requires a small AOI (≤0.2° on each axis, no wraparound)")
    urls = [
        _tile(x, y)
        for x in range(math.floor(w), math.ceil(e))
        for y in range(math.floor(s), math.ceil(n))
    ]
    bounds = (w, s, e, n)
    key = hashlib.sha256(repr((urls, bounds)).encode()).hexdigest()[:24]
    cache.mkdir(exist_ok=True, parents=True)
    path = cache / f"glo30-{key}.tif"
    if not path.exists():
        with TemporaryDirectory(dir=cache) as tmp:
            clip = Path(tmp) / "window.tif"
            _window(urls, bounds, clip)
            clip.replace(path)
    meta = DatasetMetadata(
        ", ".join(urls),
        "Copernicus DEM licence https://copernicus-dem-30m.s3.amazonaws.com/readme.html",
        "m",
        30.0,
        "Copernicus GLO-30 Public DSM (includes vegetation and structures)",
        [
            f"COG subset {bounds} cached at {path}",
            "Produced using Copernicus WorldDEM-30 © DLR e.V. 2010–2014 and © Airbus Defence and Space GmbH 2014–2018, provided under COPERNICUS by the European Union and ESA. All rights reserved.",
        ],
    )
    return path, meta


PROVIDERS: dict[str, Provider] = {"local": local, "copernicus": copernicus}


def acquire(
    area: Area, elevation: Elevation, cache: Path
) -> tuple[Path, StudyArea | None, DatasetMetadata]:
    """Return raster, projected AOI (None uses entire raster) and provenance."""
    aoi = study_area(area)
    key = elevation.provider
    if key == "auto":
        key = "local" if elevation.local_file else "copernicus"
    if key not in PROVIDERS:
        raise ValueError(f"Unknown provider {key}. Choose from {list(PROVIDERS)}.")
    path, metadata = PROVIDERS[key](aoi, elevation, Path(cache))
    if aoi is None and area.target_crs != "auto":
        target = metric(area.target_crs)
        with rasterio.open(path) as src:
            if not src.crs:
                raise ValueError("Missing source CRS")
            footprint = box(*src.bounds)
            aoi = StudyArea(
                _project(segmentize(footprint, max(src.res) * 10), src.crs, target),
                target,
                area.name,
            )
    return path, aoi, metadata
