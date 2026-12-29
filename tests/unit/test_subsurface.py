import json

import numpy as np
import pytest
import rasterio
from rasterio.transform import from_origin

from goldflow import geology, geophysics
from goldflow.core.config import Data, Layer, SurveyLayer
from goldflow.core.models import TerrainModel
from goldflow.terrain import synthetic


@pytest.fixture(scope="module")
def creek():
    return synthetic()


def test_optional_absent(creek):
    data = Data()
    for synthetic_mode in [True, False]:
        model = geology.build(*creek, data, synthetic_mode)
        assert not model.holes and not model.boundaries and model.bedrock_m is None
        assert geophysics.build(*creek, data.geophysics, synthetic_mode) is None
    with pytest.warns(UserWarning, match="No borehole"):
        assert not geology.build(*creek, Data(boreholes=Layer(enabled=True)), False).holes
    with pytest.warns(UserWarning, match="No geophysics"):
        assert geophysics.build(*creek, SurveyLayer(enabled=True), False) is None


def test_round_trip_and_section(tmp_path, creek):
    terrain, network = creek
    data = Data(
        boreholes=Layer(enabled=True),
        geology=Layer(enabled=True),
        geophysics=SurveyLayer(enabled=True),
    )
    model = geology.build(*creek, data, True)
    survey = geophysics.build(*creek, data.geophysics, True)
    assert np.all(model.bedrock_m <= terrain.elevation)
    assert sum(geology.bedrock_contact(h) is None for h in model.holes) == 2
    assert survey.provenance == "synthetic"
    figure = geology.cross_section(terrain, network, model, survey)
    assert {"gravel", "resistivity", "Ground"} <= {t.name for t in figure.data}
    data.boreholes.local_file = tmp_path / "holes.csv"
    geology.intervals_frame(model.holes).to_csv(data.boreholes.local_file, index=False)
    data.geophysics.local_file = tmp_path / "profile.csv"
    survey.points.to_csv(data.geophysics.local_file, index=False)
    data.geology.local_file = tmp_path / "map.geojson"
    data.geology.crs = terrain.crs
    data.geology.local_file.write_text(
        json.dumps({"type": "FeatureCollection", "features": model.boundaries})
    )
    imported = geology.build(*creek, data, False)
    profile = geophysics.build(*creek, data.geophysics, False)
    np.testing.assert_allclose(imported.bedrock_m, model.bedrock_m)
    assert imported.boundaries[0]["geometry"]["type"] == "Polygon"
    np.testing.assert_allclose(profile.points.distance_m, survey.points.distance_m)


def test_idw_and_angled_logs(tmp_path):
    source = tmp_path / "log.csv"
    source.write_text(
        "id,x,y,elevation_m,depth_m,dip_deg,azimuth_deg,top_m,bottom_m,lithology\n"
        "A,0,0,100,8,-90,0,4,8,bedrock\n"
        "B,2,0,100,9,-90,0,8,9,bedrock\n"
        "C,1,0,100,2,-90,0,0,2,gravel\n"
        "D,0,0,100,11,-30,90,10,11,bedrock\n"
    )
    a, b, c, d = geology.read_boreholes(source, "LOCAL")
    np.testing.assert_allclose(geology.bedrock_contact(d), [5 * np.sqrt(3), 0, 95], atol=1.0e-12)
    terrain = TerrainModel(np.arange(3), np.array([0]), np.full((1, 3), 100.0), "LOCAL", 1.0)
    assert geology.interpolate_bedrock(terrain, [c]) is None
    np.testing.assert_allclose(
        geology.interpolate_bedrock(terrain, [a, b, c]), [[96.0, 94.0, 92.0]]
    )
    source.write_text(source.read_text() + "C,1,0,100,2,-90,0,1,2,sand\n")
    with pytest.raises(ValueError, match="Overlapping"):
        geology.read_boreholes(source, "LOCAL")


def test_survey_raster_and_points(tmp_path):
    path = tmp_path / "survey.tif"
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        count=1,
        height=2,
        width=2,
        dtype="float32",
        crs="EPSG:4326",
        transform=from_origin(-0.5, 0.5, 1, 1),
        nodata=-9999,
    ) as dst:
        dst.write(np.array([[3, -9999], [-9999, -9999]], dtype="float32"), 1)
    survey = geophysics.read_survey(path, "magnetic", "T", "EPSG:3857")
    np.testing.assert_allclose(survey.points, [[0, 0, 3]])
    csv = tmp_path / "points.csv"
    csv.write_text("x,y,value\n1,0,4\n")
    point = geophysics.read_survey(csv, "magnetic", "T", "EPSG:3857", "EPSG:4326")
    assert point.points.x.iloc[0] == pytest.approx(111319.49)
    csv.write_text("x,y,value\n1,0,NaN\n")
    with pytest.raises(ValueError, match="Nonfinite"):
        geophysics.read_survey(csv, "magnetic", "T", "EPSG:3857")
