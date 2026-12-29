"""Analytic verification of the optional 2D solver, independent of field imports."""

import os
from pathlib import Path
from runpy import run_path

import pytest

os.environ.setdefault("OMP_NUM_THREADS", "1")
pytest.importorskip("anuga", minversion="4.2.0")
benchmark = run_path(
    str(Path(__file__).resolve().parents[2] / "studies/wingdam/hydro2d/benchmark.py")
)
run = benchmark["run"]


def test_tilted_plane_mesh_refinement():
    coarse, medium, fine = [run(dx_m=h, algorithm="DE0") for h in (4, 2, 1)]
    for result in (coarse, medium, fine):
        assert result.duration_s == pytest.approx(60)
        assert result.steps > 100
        assert result.max_budget_residual_m3 < 1e-8
        assert result.transverse_speed_m_s < 0.0002
    for a, b in ((coarse, medium), (medium, fine)):
        assert b.steps > a.steps
        assert 0 < b.max_dt_s < 0.6 * a.max_dt_s
        assert b.depth_error_m < 0.6 * a.depth_error_m
        assert b.speed_error_m_s < 0.6 * a.speed_error_m_s
        assert b.discharge_error_fraction < 0.6 * a.discharge_error_fraction
    assert fine.discharge_error_fraction < 0.0003


def test_preserve_normal_flow_without_writing_mesh(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    result = run()
    assert not list(tmp_path.glob("*.sww"))
    assert result.gravity_m_s2 == pytest.approx(9.8)
    assert result.depth_error_m < 1e-8
    assert result.speed_error_m_s < 1e-8
    assert result.discharge_error_fraction < 1e-8
    assert result.max_budget_residual_m3 < 1e-8


def test_distributed_source_and_water_balance():
    result = run(inlet="source")
    assert result.source_m3 == pytest.approx(12.9466420487546 * 60, rel=1e-10)
    assert result.boundary_m3 < 0
    assert result.max_budget_residual_m3 < 1e-8
    assert result.depth_error_m < 0.001
    assert result.discharge_error_fraction < 0.001


def test_at_rest_start_and_reduced_timestep():
    a, b = [run(start_at_rest=True, duration_s=180, cfl=cfl) for cfl in (1.0, 0.5)]
    assert b.max_dt_s < 0.6 * a.max_dt_s
    for result in a, b:
        assert result.duration_s == pytest.approx(180.0)
        assert result.depth_error_m < 0.0001
        assert result.speed_error_m_s < 0.0001
        assert result.max_budget_residual_m3 < 1e-8
