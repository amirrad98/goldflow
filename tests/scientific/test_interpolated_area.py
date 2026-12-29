"""Analytic checks for the archived Wingdam linear-stress area diagnostic."""

from itertools import combinations
from pathlib import Path
from runpy import run_path

import numpy as np
import pytest
from scipy.spatial import ConvexHull

fractions = run_path(
    str(Path(__file__).resolve().parents[2] / "studies/wingdam/survey_update/interpolated_area.py")
)["fractions"]


def test_linear_stress_includes_equality_and_resolves_partial_cells():
    # An edge alone has zero area. A uniform field exactly at threshold has full area.
    stress = np.array([[1, 1, 1], [1, 1, 2], [2, 2, 2], [0, 2, 2], [0, 0, 2], [0, 1, 2]])
    expected = [1, 0, 0, 1 / 4, 3 / 4, 1 / 2]
    np.testing.assert_allclose(fractions(stress[:, None, :], 1), expected)


def test_different_days_limit_different_parts_of_the_same_triangle():
    # In reference coordinates x >= 0, y >= 0, x+y <= 1, stresses 2x and
    # 2y leave a square of area 1/4, half of the triangle. Interpolating
    # vertex maxima instead would leave only a quarter of the triangle.
    v = np.array([[[0, 2, 0], [0, 0, 2]]], dtype=float)
    np.testing.assert_allclose(fractions(v, 1), [0.5])
    np.testing.assert_allclose(fractions(v.max(axis=1, keepdims=True), 1), [0.25])
    # Add 2(1-x-y) to exclude the opposite corner. Below 2/3 Pa no area remains.
    v = np.concatenate([v, [[[2, 0, 0]]]], axis=1)
    np.testing.assert_allclose(fractions(v, 1), [0.25])
    np.testing.assert_allclose(fractions(v, 0.6), [0.0])
    np.testing.assert_allclose(fractions(v[:, [2, 2, 1, 0], ::-1], 1), [0.25])


def test_stress_coverage_is_monotonic_and_rejects_missing_data():
    v = np.random.default_rng(317).uniform(0, 10, (20, 11, 3))
    area = np.stack([fractions(v, p) for p in range(11)])
    assert np.all(np.diff(area, axis=0) >= -1e-14)
    np.testing.assert_array_equal(area[0], 0)
    np.testing.assert_array_equal(area[-1], 1)
    v[3, 4, 0] = np.nan
    with pytest.raises(ValueError, match="finite"):
        fractions(v, 10)


def test_half_plane_clipping_agrees_with_independent_corner_enumeration():
    """Construct feasible polygons from every pair of intersecting boundary lines."""
    rng = np.random.default_rng(57)
    for days in (1, 2, 3, 7, 29):
        triangles = rng.exponential(1, size=(325, days, 3))
        ratios = fractions(triangles, 1.3)
        i, j = np.array(list(combinations(range(days + 3), 2))).T
        for v, ratio in zip(triangles, ratios, strict=True):
            # Express the daily limits and triangle boundaries as A @ [x, y] <= b.
            a = np.vstack((v[:, 1:] - v[:, 0, None], [[-1, 0], [0, -1], [1, 1]]))
            b = np.r_[1.3 - v[:, 0], [0, 0, 1]]
            det = a[i, 0] * a[j, 1] - a[i, 1] * a[j, 0]
            x = (b[i] * a[j, 1] - b[j] * a[i, 1]) / det
            y = (a[i, 0] * b[j] - a[j, 0] * b[i]) / det
            corners = np.column_stack([x, y])
            feasible = corners[(corners @ a.T <= b + 1e-11).all(axis=1)]
            expected = 2 * ConvexHull(feasible).volume if len(feasible) > 2 else 0.0
            assert ratio == pytest.approx(expected, abs=1e-12)
