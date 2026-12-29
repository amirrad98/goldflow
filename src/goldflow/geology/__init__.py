"""Measured-depth logs, mapped formations and a preliminary bedrock surface."""

import json
import warnings
from dataclasses import asdict
from pathlib import Path
from typing import Protocol

import numpy as np
import pandas as pd
from pyproj import Transformer
from shapely.geometry import LineString, mapping, shape
from shapely.ops import transform

from goldflow.core.config import Data, Layer
from goldflow.core.models import (
    Borehole,
    DrainageNetwork,
    GeologicalInterval,
    GeologicalModel,
    TerrainModel,
)


class Reconstruction(Protocol):
    """An alternative estimator could return stochastic realizations with uncertainties."""

    def __call__(
        self, terrain: TerrainModel, holes: list[Borehole], seed: int
    ) -> GeologicalModel: ...


class PaleochannelDetector(Protocol):
    def __call__(self, terrain: TerrainModel, model: GeologicalModel) -> list[LineString]: ...


def read_boreholes(path: Path, crs: str, source_crs: str | None = None) -> list[Borehole]:
    """Read a long CSV. Each interval repeats its collar and total drilled depth."""
    rows = pd.read_csv(
        path, dtype={"id": "string", "lithology": "string"}, keep_default_na=False, na_values=[""]
    )
    geometry = ["x", "y", "elevation_m", "depth_m", "dip_deg", "azimuth_deg"]
    for key, default in {"dip_deg": -90.0, "azimuth_deg": 0.0, "assay_g_t": np.nan}.items():
        if key not in rows:
            rows[key] = default
    required = ["id", *geometry, "top_m", "bottom_m", "lithology"]
    missing = set(required) - set(rows)
    if missing:
        raise ValueError(f"Missing borehole fields: {sorted(missing)}")
    if rows[required].isna().any().any() or any(
        (rows[k].str.strip() == "").any() for k in ["id", "lithology"]
    ):
        raise ValueError("Blank borehole fields")
    numeric = geometry + ["top_m", "bottom_m"]
    for column in [*numeric, "assay_g_t"]:
        rows[column] = pd.to_numeric(rows[column])
    if not np.isfinite(rows[numeric]).all().all() or not np.isfinite(rows.assay_g_t.dropna()).all():
        raise ValueError("Nonfinite borehole fields")
    if source_crs and source_crs != crs:
        rows["x"], rows["y"] = Transformer.from_crs(source_crs, crs, always_xy=True).transform(
            rows.x.tolist(), rows.y.tolist(), errcheck=True
        )
    holes = []
    for key, log in rows.sort_values("top_m").groupby("id"):
        collar = log.iloc[0]
        if (log[geometry].nunique() != 1).any() or not (
            -90 <= collar.dip_deg < 0 and 0 <= collar.azimuth_deg < 360
        ):
            raise ValueError(f"Invalid or inconsistent collar for {key}")
        intervals = []
        previous = 0.0
        for row in log.itertuples():
            if not previous <= row.top_m < row.bottom_m <= collar.depth_m:
                raise ValueError(f"Overlapping or invalid interval for {key}")
            assay = None if pd.isna(row.assay_g_t) else row.assay_g_t
            intervals.append(
                GeologicalInterval(row.top_m, row.bottom_m, row.lithology.strip().lower(), assay)
            )
            previous = row.bottom_m
        holes.append(Borehole(key, intervals=intervals, **{k: float(collar[k]) for k in geometry}))
    return holes


def intervals_frame(holes: list[Borehole]) -> pd.DataFrame:
    """Invert the long CSV import in terrain coordinates."""
    rows = []
    for hole in holes:
        collar = asdict(hole)
        for interval in collar.pop("intervals"):
            rows.append({**collar, **interval})
    return pd.DataFrame(
        rows,
        columns=[
            "id",
            "x",
            "y",
            "elevation_m",
            "depth_m",
            "dip_deg",
            "azimuth_deg",
            "top_m",
            "bottom_m",
            "lithology",
            "assay_g_t",
        ],
    )


def _trace(hole: Borehole, depth: float) -> tuple[float, float, float]:
    dip, bearing = np.radians([hole.dip_deg, hole.azimuth_deg])
    horizontal = 0.0 if hole.dip_deg == -90 else depth * np.cos(dip)
    return (
        hole.x + horizontal * np.sin(bearing),
        hole.y + horizontal * np.cos(bearing),
        hole.elevation_m + depth * np.sin(dip),
    )


def bedrock_contact(hole: Borehole) -> tuple[float, float, float] | None:
    """The first explicitly logged bedrock top. Never infer a contact at total depth."""
    depths = [i.top_m for i in hole.intervals if i.lithology.lower() == "bedrock"]
    return _trace(hole, min(depths)) if depths else None


def interpolate_bedrock(terrain: TerrainModel, holes: list[Borehole]) -> np.ndarray | None:
    """Inverse squared distance in plan view, clipped to the DEM. Honor exact locations."""
    contacts = [p for hole in holes if (p := bedrock_contact(hole)) is not None]
    if not contacts:
        return None
    zsum, wsum, exact, counts = np.zeros((4, *terrain.elevation.shape))
    for x, y, z in contacts:
        d2 = (terrain.x[None, :] - x) ** 2 + (terrain.y[:, None] - y) ** 2
        hit = d2 == 0
        weights = np.divide(1.0, d2, out=np.zeros_like(d2, dtype=float), where=~hit)
        zsum += z * weights
        wsum += weights
        exact[hit] += z
        counts[hit] += 1
    surface = np.where(counts > 0, exact, zsum) / np.where(counts > 0, counts, wsum)
    return np.minimum(surface, terrain.elevation)


def _boundaries(layer: Layer, crs: str) -> list[dict]:
    path = layer.local_file
    if path.suffix.lower() == ".gpkg":
        import geopandas as gpd

        frame = gpd.read_file(path)
        if frame.crs is None and layer.crs:
            frame = frame.set_crs(layer.crs)
        return list(frame.to_crs(crs).iterfeatures())
    document = json.loads(path.read_text())
    features = document["features"]
    source = layer.crs or document.get("crs") or "EPSG:4326"
    if isinstance(source, dict):
        source = source["properties"]["name"]
    project = Transformer.from_crs(source, crs, always_xy=True).transform if source != crs else None
    for feature in features:
        geom = shape(feature["geometry"])
        if project:
            geom = transform(project, geom)
        if geom.is_empty or not geom.is_valid:
            raise ValueError("Invalid geological boundary")
        feature["geometry"] = mapping(geom)
    return features


def centerline(network: DrainageNetwork) -> LineString:
    """Follow the first source continuously to the outlet."""
    i = int(network.sources[0])
    vertices = [network.start[i]]
    while i != -1:
        if len(vertices) > len(network.start):
            raise ValueError("Cycle in network")
        vertices.append(network.end[i])
        i = network.downstream[i]
    return LineString(vertices)


def _synthetic(terrain: TerrainModel, network: DrainageNetwork) -> list[Borehole]:
    line = centerline(network)
    holes = []
    for i, t in enumerate(np.linspace(0.07, 0.93, 8)):
        p = line.interpolate(t, normalized=True)
        z = terrain.elevation[np.argmin(abs(terrain.y - p.y)), np.argmin(abs(terrain.x - p.x))]
        depth = float(8 + 2 * np.cos(7 * t))
        intervals = [
            GeologicalInterval(0.0, 1.2, "till"),
            GeologicalInterval(1.2, 2.4, "sand"),
            GeologicalInterval(2.4, 3.5, "clay"),
        ]
        if i in (2, 6):
            depth = 4.0
            intervals.append(GeologicalInterval(3.5, depth, "gravel"))
        else:
            intervals.extend(
                [
                    GeologicalInterval(3.5, depth, "gravel", 0.02 * (i + 1)),
                    GeologicalInterval(depth, depth + 1, "bedrock"),
                ]
            )
            depth += 1
        holes.append(Borehole(f"SYN-{i + 1:02d}", p.x, p.y, float(z), depth, intervals))
    return holes


def build(
    terrain: TerrainModel, network: DrainageNetwork, data: Data, synthetic: bool
) -> GeologicalModel:
    holes, boundaries = [], []
    if data.boreholes.enabled:
        if synthetic:
            holes = _synthetic(terrain, network)
        elif data.boreholes.local_file:
            holes = read_boreholes(data.boreholes.local_file, terrain.crs, data.boreholes.crs)
        else:
            warnings.warn("No borehole CSV supplied, skipping logs", stacklevel=2)
    if data.geology.enabled:
        if synthetic:
            belt = centerline(network).buffer(12.0)
            boundaries = [
                {
                    "type": "Feature",
                    "geometry": mapping(belt),
                    "properties": {"formation": "Synthetic alluvium", "provenance": "synthetic"},
                }
            ]
        elif data.geology.local_file:
            boundaries = _boundaries(data.geology, terrain.crs)
        else:
            warnings.warn("No geological map supplied, skipping boundaries", stacklevel=2)
    surface = interpolate_bedrock(terrain, holes) if data.geology.enabled else None
    return GeologicalModel(surface, holes, None, boundaries)


def cross_section(
    terrain: TerrainModel, network: DrainageNetwork, model: GeologicalModel, survey=None
):
    from .section import plot

    return plot(terrain, network, model, survey)
