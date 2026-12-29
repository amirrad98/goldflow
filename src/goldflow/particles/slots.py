"""Location-resolved slot patches for direct particle tracking. No inferred fractures."""

import json
from pathlib import Path

import numpy as np
from pyproj import CRS, Transformer
from shapely import STRtree, points, polygons, transform
from shapely.errors import GEOSException
from shapely.geometry import shape

from goldflow.data import metric

from .storage import SlotProperties


class SlotSurvey:
    """Projected, non-overlapping polygons, each with one set of effective properties."""

    def __init__(self, footprints, properties, crs):
        self.crs = metric(crs)
        self.properties = tuple(SlotProperties.model_validate(row) for row in properties)
        geom = tuple(footprints)
        if not geom or len(geom) != len(self.properties):
            raise ValueError("Require a nonempty polygon survey with one property set per feature")
        if any(
            g.geom_type not in ("Polygon", "MultiPolygon")
            or g.is_empty
            or not g.is_valid
            or not np.isfinite(g.bounds).all()
            or g.area <= 0
            for g in geom
        ):
            raise ValueError("Require finite, valid survey polygons with positive area")
        self.index = STRtree(geom)
        left, right = self.index.query(geom, predicate="intersects")
        for i, j in zip(left, right, strict=True):
            if i < j and geom[i].intersection(geom[j]).area > 0:
                raise ValueError("Overlapping slot patches give ambiguous opening fractions")

    @classmethod
    def read(cls, path, target_crs, source_crs=None):
        """Read a GeoJSON FeatureCollection. Untagged coordinates default to WGS84 lon/lat."""
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        if (
            not isinstance(data, dict)
            or data.get("type") != "FeatureCollection"
            or not isinstance(data.get("features"), list)
        ):
            raise ValueError("Expected a GeoJSON FeatureCollection")
        declared = data.get("crs")
        if declared is not None:
            if (
                not isinstance(declared, dict)
                or declared.get("type") != "name"
                or not isinstance(declared.get("properties"), dict)
                or not isinstance(declared["properties"].get("name"), str)
                or not declared["properties"]["name"].strip()
            ):
                raise ValueError("Expected a named CRS")
            tag = CRS.from_user_input(declared["properties"]["name"])
            if source_crs is not None and tag != CRS.from_user_input(source_crs):
                raise ValueError("Conflicting source CRS for slot patches")
            source_crs = tag
        project = Transformer.from_crs(
            source_crs or "EPSG:4326", metric(target_crs), always_xy=True
        )
        geom = []
        properties = []
        for i, f in enumerate(data["features"], 1):
            if (
                not isinstance(f, dict)
                or f.get("type") != "Feature"
                or not isinstance(f.get("properties"), dict)
                or not isinstance(f.get("geometry"), dict)
                or f["geometry"].get("type") not in ("Polygon", "MultiPolygon")
            ):
                raise ValueError(f"Expected a polygon Feature with properties at record {i}")
            try:
                footprint = shape(f["geometry"])
            except (
                KeyError,
                AttributeError,
                IndexError,
                TypeError,
                ValueError,
                GEOSException,
            ) as exc:
                raise ValueError(f"Invalid slot survey geometry at record {i}") from exc
            geom.append(
                transform(
                    footprint,
                    lambda xy: np.column_stack(project.transform(*xy.T, errcheck=True)),
                )
            )
            properties.append(f["properties"])
        return cls(geom, properties, target_crs)

    def check_domain(self, mesh, origin, crs):
        if crs is None or CRS.from_user_input(metric(crs)) != CRS.from_user_input(self.crs):
            raise ValueError("Specify the matching projected mesh CRS for slot surveys")
        inside = polygons(mesh.v[mesh.inside] + np.asarray(origin, float))
        if not len(self.index.query(inside, predicate="intersects")[0]):
            raise ValueError("No slot survey polygon intersects the tracking domain")

    def lookup(self, xy):
        """Return one-based feature numbers at actual landings, zero outside the survey."""
        xy = np.asarray(xy, float)
        if xy.ndim != 2 or xy.shape[1] != 2 or not np.isfinite(xy).all():
            raise ValueError("Expected finite landing coordinates")
        point, patch = self.index.query(points(xy), predicate="covered_by")
        if len(np.unique(point)) != len(point):
            raise ValueError("Ambiguous landing on a shared survey boundary")
        labels = np.zeros(len(xy), int)
        labels[point] = patch + 1
        return labels
