"""End-to-end verification using local artificial data only."""

import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import rasterio
from pydantic import ValidationError
from rasterio.transform import from_origin

from goldflow.cli import DEMO
from goldflow.core.config import Config, load_config
from goldflow.export import export
from goldflow.pipeline import run


def test_installed_demo(tmp_path):
    root = tmp_path / "demo"
    result = subprocess.run(
        [sys.executable, "-m", "goldflow.cli", "demo", "--output", str(root)],
        check=True,
        capture_output=True,
        text=True,
    )
    assert "SYNTHETIC" in result.stdout
    assert load_config(DEMO) == load_config(
        Path(__file__).parents[2] / "configs/synthetic_demo.yaml"
    )
    stats = pd.read_csv(root / "summary.csv")
    assert list(stats.scenario) == ["low_flow", "normal", "high_flow", "flood"]
    assert stats.mean_distance_m.is_monotonic_increasing
    assert stats.mass_error_kg.abs().max() < 1e-12
    assert (stats.remobilizations > 0).all()
    assert "Plotly.newPlot" in (root / "section.html").read_text()
    html = (root / "viewer.html").read_text()
    assert "__PAYLOAD__" not in html and "data:image/png" in html
    assert (
        json.loads((root / "catalogue.json").read_text())["datasets"]["elevation"]["provenance"]
        == "synthetic"
    )
    assert len(pd.read_csv(root / "survey.csv")) == 101
    for row in stats.itertuples():
        folder = root / "scenarios" / row.scenario
        table = pd.read_csv(folder / "accumulation.csv")
        assert table.mass_kg.sum() == pytest.approx(row.resting_kg)
        records = pd.read_csv(folder / "particles.csv")
        with np.load(folder / "trajectories.npz") as frames:
            assert frames["xy"].shape == (120, 2000, 2)
            np.testing.assert_allclose(frames["xy"][-1], records[["x", "y"]])
            np.testing.assert_array_equal(frames["states"][-1], records.state)
            assert np.isfinite(frames["xy"]).all()
            assert np.any(frames["xy"][-1] != frames["xy"][0])
        assert (
            records.distance_m[records.diameter_m < 0.0001].mean()
            > records.distance_m[records.diameter_m > 0.002].mean()
        )


def test_real_mode_local_raster_and_calibrated_network(tmp_path):
    path = tmp_path / "grid.tif"
    y, x = np.indices((24, 32))
    with rasterio.open(
        path,
        "w",
        driver="GTiff",
        width=32,
        height=24,
        crs=32631,
        count=1,
        dtype="float64",
        transform=from_origin(499980, 120, 2, 2),
    ) as ds:
        ds.write(80 - 0.02 * x + 0.05 * abs(y - 12), 1)
    study = tmp_path / "config.yaml"
    study.write_text("""
project: {name: test, mode: real}
data:
  elevation: {provider: local, local_file: grid.tif, licence: test}
hydrology: {scenarios: [normal]}
particles: {count: 100}
simulation: {duration_seconds: 50}
""")
    cfg = load_config(study)
    exp = run(cfg)
    assert exp.terrain.crs == "EPSG:32631"
    assert exp.geology.holes == [] and exp.survey is None and exp.geology.bedrock_m is None
    assert exp.metadata["network"].provenance == "estimated"
    root = export(exp, tmp_path / "case")
    assert not (root / "section.html").exists()
    assert (root / "viewer.html").is_file()
    table = pd.read_csv(root / "network.csv")
    table.width_m = 6.0
    table.to_csv(tmp_path / "measured.csv", index=False)
    cfg.data.network.enabled = True
    cfg.data.network.local_file = tmp_path / "measured.csv"
    cfg.visualization.enabled = False
    new = run(cfg)
    assert new.metadata["network"].provenance == "user supplied"
    assert (new.network.width_m == 6).all()
    assert (new.runs["normal"].field.depth_m > exp.runs["normal"].field.depth_m).all()
    new_root = export(new, root)
    assert root != new_root and not (new_root / "viewer.html").exists()
    table.loc[0, "discharge_fraction"] = 0.4
    table.to_csv(tmp_path / "measured.csv", index=False)
    with pytest.raises(ValueError, match="balance"):
        run(cfg)


def test_optional_off_and_ensemble(tmp_path):
    cfg = Config.model_validate(
        {
            "project": {"mode": "synthetic"},
            "hydrology": {"scenarios": ["normal"]},
            "analysis": {"uncertainty": True, "samples": 3},
            "particles": {"count": 150},
            "simulation": {"duration_seconds": 45},
            "visualization": {"enabled": False},
        }
    )
    a, b = run(cfg), run(cfg)
    pd.testing.assert_frame_equal(a.samples, b.samples)
    assert len(a.samples) == 3 and a.samples.discharge_m3_s.nunique() == 3
    assert a.samples.discharge_m3_s.between(2.4, 3.6).all()
    assert a.samples.roughness_multiplier.between(0.8, 1.2).all()
    assert a.geology.holes == [] and a.survey is None
    root = export(a, tmp_path / "tiny")
    assert (root / "quantiles.csv").is_file()
    assert not (root / "viewer.html").exists()


@pytest.mark.parametrize(
    "settings",
    [
        {"project": {"mode": "real"}},
        {"project": {"mode": "synthetic"}, "study_area": {"bounding_box": [0, 0, 1, 1]}},
        {"project": {"mode": "real"}, "study_area": {"center_coordinates": [1.0, 2.0]}},
        {"project": {"mode": "synthetic"}, "particles": {"diameters_mm": [0]}},
        {"project": {"mode": "synthetic"}, "hydrology": {"scenarios": ["../outside"]}},
        {"project": {"mode": "synthetic"}, "particles": {"densitty": 2650}},
    ],
)
def test_invalid_configuration(settings):
    with pytest.raises(ValidationError):
        Config.model_validate(settings)


def test_missing_dem_never_falls_back(tmp_path):
    cfg = Config.model_validate(
        {
            "project": {"mode": "real"},
            "data": {"elevation": {"local_file": tmp_path / "missing.tif"}},
        }
    )
    with pytest.raises(FileNotFoundError):
        run(cfg)
