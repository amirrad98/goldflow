"""Geometry and dry-cell safeguards for the fixed-position grid comparison."""

from importlib import import_module
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from goldflow.hydrology.streamlines import Triangles


@pytest.fixture
def fixture(monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]))
    audit = import_module("studies.wingdam.scripts.face_audit")
    grid = {
        "origin": np.array([560000.0, 5810000.0]),
        "xy": np.array([[0, 0], [2, 0], [2, 2], [0, 2]]),
        "cells": np.array([[0, 1, 2], [0, 2, 3]]),
        "q": audit.COMMON,
        "active": np.array([[True, False]] + [[True, True]] * 4),
        "tau": np.tile([1.0, 20.0], (5, 1)),
    }
    return audit, grid


def test_edge_distance_and_vertex_tie(fixture):
    audit, grid = fixture
    mesh = Triangles(grid["xy"], grid["cells"], [False] * 2, [False] * 2)
    points = np.array([[1, 1], [0.5, 1], [2, 2]])
    gap, neighbour, tied = audit.closest_edge(mesh, np.array([0, 1, 0]), points)
    np.testing.assert_allclose(gap, [0, 0.5 / np.sqrt(2), 0])
    np.testing.assert_array_equal(neighbour, [1, 0, -1])
    np.testing.assert_array_equal(tied, [False, False, True])
    with pytest.raises(ValueError, match="outside"):
        audit.closest_edge(mesh, np.array([0]), points[[1]])


def test_remesh_ties_dry_cells_and_preserved_topology(fixture):
    audit, grid = fixture
    xy = np.array([[1, 1], [0.5, 1], [3, 1]]) + grid["origin"]
    sites = pd.DataFrame(
        {
            "id": [0, 1, 2],
            "zone": 1,
            "cell": [0, 1, 1],
            "critical_pa": 10.0,
            "always_subcritical": False,
            "x_m": xy[:, 0],
            "y_m": xy[:, 1],
        }
    )
    remesh = audit.compare("fine", grid, grid, sites)
    assert remesh.assignment.tolist() == ["tie", "unique", "outside"]
    assert remesh.wet_flows.tolist() == [0, 4, 0]
    assert remesh.above_flows.tolist() == [0, 4, 0]
    assert remesh.tau_Q0799_pa.isna().all()
    same = audit.compare("cut", grid, grid, sites.iloc[:2])
    assert same.wet_flows.tolist() == [5, 4]
    assert same.above_flows.tolist() == [0, 4]
    with pytest.raises(ValueError, match="discharge"):
        audit.sample(grid, [7.98], np.array([0]))


def test_discard_restarts_and_check_exposure_only_while_both_wet(fixture, tmp_path):
    audit, grid = fixture
    grid.update(s=np.ones(2), length=2, areas=np.full(2, 2))
    # The point sits on the diagonal. The near side is subcritical for 1 mm gold.
    # The other side is wet only on days 3 and 36, with cover only on day 3.
    q = np.full(105, audit.COMMON[0])
    q[[2, 35]] = audit.COMMON[-1]
    pd.DataFrame({"q_m3_s": q, "persistent_n": 1, "block": np.arange(105) // 35 + 1}).to_csv(
        tmp_path / "daily.csv", index=False
    )
    x, y = grid["origin"]
    pd.DataFrame([{"x0": x, "y0": y, "x1": x + 2, "y1": y}]).to_csv(
        tmp_path / "by_reach.csv", index=False
    )
    pd.DataFrame({"same_d105_n": (np.arange(20) == 10).astype(int)}).to_csv(
        tmp_path / "zones.csv", index=False
    )
    counts = np.zeros((105, 3), int)
    counts[6:, 1] = 1
    cover = np.zeros_like(counts, float)
    cover[2] = 0.03
    np.savez(
        tmp_path / "trajectories.npz",
        xy=np.broadcast_to(grid["origin"] + 1, (105, 3, 2)),
        distance_m=np.tile([1, 1, 0], (105, 1)),
        remobilizations=counts,
        states=np.where(cover > 0, 4, 3),
        cover_m=cover,
        cell=np.zeros_like(counts),
        diameter_m=np.full(3, 0.001),
    )
    table = audit.residents(tmp_path, grid)
    assert table.id.tolist() == [0]
    row = table.iloc[0]
    assert row.on_face and row.always_subcritical and row.both_wet_days == 2
    assert row.days_mean_above == 2 and row.days_mean_above_exposed == 1
    assert row.first_day_mean_above == 3 and row.days_mean_above_exposed_d3_35 == 0
