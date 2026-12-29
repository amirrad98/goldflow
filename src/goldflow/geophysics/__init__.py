"""Scalar survey products, kept separate from inferred lithology and transport."""

import warnings
from pathlib import Path
from typing import Protocol

import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer

from goldflow.core.config import SurveyLayer
from goldflow.core.models import DrainageNetwork, GeologicalModel, GeophysicalSurvey, TerrainModel


class Inversion(Protocol):
    """Supply instrument geometry, noise model and solver configuration in the adapter."""

    def invert(
        self, surveys: list[GeophysicalSurvey], terrain: TerrainModel, geology: GeologicalModel
    ) -> list[GeophysicalSurvey]: ...


def read_survey(
    path: Path, kind: str, units: str, crs: str, source_crs: str | None = None
) -> GeophysicalSurvey:
    """Read an XY table or a first-band raster as a point cloud, preserving profile metadata."""
    if not kind.strip() or not units.strip():
        raise ValueError("Survey kind and units are required")
    if path.suffix.lower() == ".csv":
        points = pd.read_csv(path)
    else:
        with rasterio.open(path) as src:
            source_crs = src.crs or source_crs
            if not source_crs:
                raise ValueError("Survey raster needs a CRS")
            grid = src.read(1, masked=True)
            r, c = np.where(~np.ma.getmaskarray(grid) & np.isfinite(grid.data))
            x, y = rasterio.transform.xy(src.transform, r, c)
            points = pd.DataFrame(
                {"x": x, "y": y, "value": grid.data[r, c] * src.scales[0] + src.offsets[0]}
            )
    if points.empty or not {"x", "y", "value"} <= set(points):
        raise ValueError("Survey requires nonempty x, y, value")
    for key in ["x", "y", "value", "distance_m", "elevation_m"]:
        if key in points:
            points[key] = pd.to_numeric(points[key])
            if not np.isfinite(points[key]).all():
                raise ValueError(f"Nonfinite survey {key}")
    if source_crs and source_crs != crs:
        points["x"], points["y"] = Transformer.from_crs(source_crs, crs, always_xy=True).transform(
            points.x.tolist(), points.y.tolist(), errcheck=True
        )
    return GeophysicalSurvey(kind, units, points, crs, "imported")


def build(
    terrain: TerrainModel, network: DrainageNetwork, layer: SurveyLayer, synthetic: bool
) -> GeophysicalSurvey | None:
    if not layer.enabled:
        return None
    if synthetic:
        from goldflow.geology import centerline

        line = centerline(network)
        t = np.linspace(0, 1, 101)
        points = [line.interpolate(u, normalized=True) for u in t]
        frame = pd.DataFrame(
            {
                "x": [p.x for p in points],
                "y": [p.y for p in points],
                "value": 150.0 + 30 * np.sin(10 * t) - 65 * np.exp(-(((t - 0.46) / 0.12) ** 2)),
                "profile": "SYN-A",
                "distance_m": t * line.length,
            }
        )
        return GeophysicalSurvey("resistivity", "ohm m", frame, terrain.crs, "synthetic")
    if not layer.local_file:
        warnings.warn("No geophysics file supplied, skipping survey", stacklevel=2)
        return None
    return read_survey(layer.local_file, layer.kind, layer.units, terrain.crs, layer.crs)
