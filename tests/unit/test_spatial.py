import json

import numpy as np
import pytest
import rasterio
from pyproj import CRS
from rasterio.transform import from_origin
from shapely.geometry import box, mapping

from goldflow.core.config import Area, Elevation
from goldflow.data import acquire, study_area
from goldflow.terrain import align, derivatives, profile, reconstruct, synthetic


def _plane(path, sign=-1):
    z = 100.0 + sign * np.tile(np.arange(20) * 0.02, (10, 1))
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        crs=32631,
        width=20,
        height=10,
        count=1,
        dtype="float64",
        transform=from_origin(499980, 20, 2, 2),
    ) as f:
        f.write(z, 1)


def test_local_plane(tmp_path):
    src = tmp_path / "elev.tif"
    _plane(src)
    path, aoi, meta = acquire(Area(), Elevation(local_file=src, licence="test"), tmp_path)
    assert meta.licence == "test" and meta.resolution_m == 2
    t, n = reconstruct(path, aoi)
    assert t.crs == "EPSG:32631"
    assert t.elevation.shape == (10, 20)
    np.testing.assert_allclose(n.slope, 0.01)
    np.testing.assert_allclose(profile(t, n)["distance_m"], np.arange(20) * 2.0)
    d = derivatives(t)
    np.testing.assert_allclose(d["curvature"], 0, atol=1e-12)
    np.testing.assert_allclose(d["slope"], 0.01)
    np.testing.assert_allclose(d["aspect"], 90.0)
    np.testing.assert_allclose(d["flow_direction"][:, :-1], 1.0)
    np.testing.assert_allclose(d["flow_accumulation"][:, -1], 20.0)
    np.testing.assert_allclose(align(path, t), t.elevation)
    _plane(src, sign=0)
    with pytest.raises(ValueError, match="downhill"):
        reconstruct(path, aoi)


def test_polygon_and_radius(tmp_path):
    polygon = tmp_path / "area.geojson"
    polygon.write_text(json.dumps(mapping(box(2.9999, 0.00002, 3.0001, 0.00013))))
    aoi = study_area(Area(polygon_file=polygon))
    assert aoi.crs == "EPSG:32631"
    assert aoi.geometry.area == pytest.approx(270, rel=0.02)
    with pytest.raises(ValueError, match="projected"):
        study_area(Area(polygon_file=polygon, target_crs="EPSG:4326"))
    src = tmp_path / "elev.tif"
    _plane(src)
    aoi = study_area(Area(center_coordinates=(3, 0.00009), radius_m=8))
    t, n = reconstruct(src, aoi, 1)
    assert t.elevation.shape == (16, 16)
    assert np.isnan(t.elevation[0, 0])
    assert np.isfinite(t.elevation[8, 8])
    assert (n.length_m > 0).all()


def test_synthetic_topology():
    t, n = synthetic()
    assert t.crs == "LOCAL" and len(n.sources) == 2
    mask = n.downstream >= 0
    np.testing.assert_allclose(n.end[mask], n.start[n.downstream[mask]])
    assert n.discharge_fraction[n.sources].sum() == 1.0
    assert (n.slope > 0).all()
    assert np.all(np.diff(profile(t, n)["elevation_m"]) < 0)


def test_provider_cache(tmp_path, monkeypatch):
    calls = []

    def mock_window(urls, bounds, path):
        calls.append(urls)
        _plane(path)

    monkeypatch.setattr("goldflow.data._window", mock_window)
    area = Area(bounding_box=(-0.25, -0.21, -0.24, -0.19))
    a, _, meta = acquire(area, Elevation(), tmp_path)
    b, _, _ = acquire(area, Elevation(provider="copernicus"), tmp_path)
    assert a == b and len(calls) == 1
    assert "S01_00_W001" in meta.source
    with pytest.raises(ValueError, match="small"):
        acquire(Area(bounding_box=(1, 2, 3, 4)), Elevation(), tmp_path)
    with pytest.raises(ValueError, match="Unknown"):
        acquire(area, Elevation(provider="missing"), tmp_path)


@pytest.mark.parametrize("fmt", ["las", "laz"])
def test_lidar(tmp_path, fmt):
    laspy = pytest.importorskip("laspy")
    if fmt == "laz":
        pytest.importorskip("lazrs")
    points = laspy.create()
    points.header.add_crs(CRS.from_epsg(32631))
    points.x = np.array([499980, 499980, 500020, 500020])
    points.y = np.array([20, 0, 0, 20])
    points.z = np.array([101, 101, 100, 100])
    points.classification = np.array([2, 2, 2, 2])
    path = tmp_path / f"pts.{fmt}"
    points.write(path)
    source, aoi, _meta = acquire(Area(), Elevation(local_file=path), tmp_path)
    t, n = reconstruct(source, aoi)
    assert t.elevation.shape == (10, 20)
    np.testing.assert_allclose(n.slope, 0.025)


def test_window_mosaic(tmp_path):
    from goldflow.data import _window

    src = tmp_path / "sample.tif"
    dest = tmp_path / "subset.tif"
    _plane(src)
    _window([str(src)], (499990, 4, 500010, 16), dest)
    t, n = reconstruct(dest)
    assert t.elevation.shape == (6, 10)
    np.testing.assert_allclose(n.slope, 0.01, rtol=1e-3)
