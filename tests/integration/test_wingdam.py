"""Checks on the specific Lightning Creek study, using prepared inputs and no network."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import rasterio
from shapely.geometry import LineString, Point

from goldflow.core.config import load_config
from goldflow.core.models import State
from goldflow.hydrology import solve
from goldflow.particles import critical_shear
from goldflow.pipeline import run

STUDY = Path(__file__).resolve().parents[2] / "studies" / "wingdam"
DATA = STUDY / "derived"


@pytest.fixture(scope="module")
def experiment():
    config = load_config(STUDY / "wingdam.yaml")
    assert config.project.mode == "real"
    config.hydrology.scenarios = ["p50"]
    return run(config)


def test_archived_inputs():
    manifest = json.loads((STUDY / "sources.json").read_text())
    assert all(row["url"].startswith("https://") for row in manifest["sources"])
    for row in manifest["derived"]:
        path = DATA / row["file"]
        with path.open("rb") as fh:
            assert hashlib.file_digest(fh, "sha256").hexdigest() == row["sha256"]
    for tile in ("1_3_4", "3_1_2"):
        metadata = json.loads((DATA / f"laz_{tile}.json").read_text())
        source = next(s for s in manifest["sources"] if s["file"] == tile + ".laz")
        assert source["sha256"] == metadata["sha256"]
        assert (
            metadata["points"] > metadata["retained_class_1_2"] > metadata["retained_class_2"] > 0
        )


def test_valid_survey_support_and_gauge_location(experiment):
    g = experiment.terrain
    assert g.crs == "EPSG:3157" and g.resolution_m == 1
    n = experiment.network
    assert len(n.start) == 193
    np.testing.assert_array_equal(n.end[:-1], n.start[1:])
    line = LineString(np.vstack([n.start, n.end[-1]]))
    assert line.is_simple and np.isclose(line.length, 2881.26, atol=0.01)
    assert np.isclose(n.slope @ n.length_m, 36.844, atol=0.001)
    station = json.loads((DATA / "gauge.json").read_text())
    assert station["station"] == "08KE004" and station["status"] == "Discontinued"
    assert 78 < line.distance(Point(station["x"], station["y"])) < 80
    with (
        rasterio.open(DATA / "total_returns.tif") as returns,
        rasterio.open(DATA / "elevation.tif") as z,
    ):
        assert returns.transform == z.transform and z.crs.to_epsg() == returns.crs.to_epsg() == 3157
        assert z.tags()["vertical_datum"] == "CGVD2013"
        for grid in (z, returns):
            samples = np.array(list(grid.sample(line.coords)))
            assert np.all(np.isfinite(samples) & (samples != grid.nodata))
    assert (n.trap == 0).all() and (n.discharge_fraction == 1).all()


def test_selected_flows_are_partial_record_quantiles():
    d = pd.read_csv(DATA / "daily.csv", parse_dates=["date"])
    assert d.station.eq("08KE004").all() and d.date.is_unique
    assert d.groupby(d.date.dt.year).size().to_dict() == {1938: 184, 1939: 61, 1940: 92}
    assert (d.date.diff() > pd.Timedelta(days=1)).sum() == 2 and d.flag.eq("Estimated").sum() == 35
    config = load_config(STUDY / "wingdam.yaml")
    q = [config.hydrology.discharge_m3_s[k] for k in config.hydrology.scenarios]
    np.testing.assert_allclose(q, d.q_m3_s.quantile([0.1, 0.5, 0.9, 1]).round(3))
    assert str(d.loc[d.q_m3_s.idxmax(), "date"].date()) == "1939-05-16"


def test_logs_and_magnetics_are_independent_context(experiment):
    holes = {h.id: h for h in experiment.geology.holes}
    assert len(holes) == 5 and sum(len(h.intervals) for h in holes.values()) == 206
    assert holes["WUG11-05"].dip_deg == -5.48 and holes["WUG11-05"].azimuth_deg == 257.0289
    assert all(h.dip_deg == -90 for k, h in holes.items() if k != "WUG11-05")
    assert experiment.geology.bedrock_m is None
    assert len(experiment.geology.boundaries) == 3
    assert len(experiment.survey.points) == 172
    air = pd.read_csv(DATA / "aeromagnetic_2020.csv")
    np.testing.assert_allclose(air.value - air.igrf_nt, air.rmi_nt, atol=0.051)
    assert len(air) == 5168
    uav = pd.read_csv(DATA / "uav_south.csv")
    assert len(uav) == 4861 and uav.y.max() < experiment.network.end[-1, 1]


def test_transport_budget_and_source_effect(experiment):
    result = experiment.runs["p50"].result
    p = result.particles
    assert abs(result.diagnostics["mass_error_kg"]) < 1e-12
    assert len(p.state) == 5000 and np.all(p.state != State.UNRELEASED)
    stopped = np.isin(p.state, [State.DEPOSITED, State.TRAPPED])
    np.testing.assert_array_equal(p.depositions - p.remobilizations, stopped.astype(int))
    np.testing.assert_array_equal(p.distance_m == 0, p.diameter_m == 0.003)
    # Check a scientific effect without requiring a specific RNG implementation.
    assert 0.01 < p.mass_kg[stopped & (p.distance_m > 0)].sum() < 0.025
    assert 0.11 < result.exited_mass_kg < 0.18
    for key, q in experiment.config.hydrology.discharge_m3_s.items():
        n = experiment.network
        a = solve(n, q)
        np.testing.assert_allclose(a.depth_m * n.width_m * a.velocity_m_s, q, rtol=1e-11)
        if key == "p50":
            assert a.shear_pa[0] < critical_shear(0.003, 19320)
            assert a.shear_pa.min() > critical_shear(0.001, 19320)
        if key == "p90":
            assert a.shear_pa.min() > critical_shear(0.003, 19320)
