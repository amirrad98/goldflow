"""Independent checks for the optional Wingdam widening sensitivity."""

from dataclasses import replace
from importlib import import_module
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from goldflow.core.models import DrainageNetwork
from goldflow.hydrology import solve

STUDY = Path(__file__).resolve().parents[2] / "studies/wingdam"


@pytest.fixture
def sections(monkeypatch):
    monkeypatch.syspath_prepend(str(STUDY.parents[1]))
    return import_module("studies.wingdam.flood_evidence.sections")


@pytest.fixture
def network():
    df = pd.read_csv(STUDY / "derived/network.csv")
    return DrainageNetwork(
        df[["x0", "y0"]].to_numpy(),
        df[["x1", "y1"]].to_numpy(),
        *[
            df[col].to_numpy()
            for col in ("downstream", "slope", "width_m", "manning_n", "discharge_fraction", "trap")
        ],
    )


def test_section_geometry(sections, network):
    """Integrate a rectangular base and the first sloping band independently."""
    span = pd.read_csv(STUDY / "derived/cross_sections.csv")["span_0.2m"].to_numpy()
    b = np.array(
        [
            np.mean([np.median(span[max(0, j - 3) : j + 4]) for j in (i + 1, i + 2)])
            for i in range(0, len(span) - 1, 3)
        ]
    )
    w, area, p = sections.geometry(network, np.full(len(b), 0.35))
    np.testing.assert_allclose(w, network.width_m)
    np.testing.assert_allclose(area, 0.2 * b + 0.15 * (b + network.width_m) / 2)
    np.testing.assert_allclose(p, b + 0.4 + 2 * np.hypot(0.15, (network.width_m - b) / 2))
    low = sections.field(network, 0.51)
    ref = solve(replace(network, width_m=b), 0.51)
    assert np.max(low.depth_m) < 0.2
    np.testing.assert_allclose(ref.depth_m, low.depth_m)


def test_recorded_hydraulics(sections, network):
    d = pd.read_csv(STUDY / "derived/daily.csv")
    flows = d.loc[d.date.between("1939-04-27", "1939-05-31"), "q_m3_s"].unique()
    previous = np.zeros_like(network.slope)
    for q in sorted(flows):
        state = sections.field(network, q)
        assert np.all(state.depth_m > previous)
        previous = state.depth_m
        _, a, p = sections.geometry(network, state.depth_m)
        np.testing.assert_allclose(state.velocity_m_s * a, q)
        np.testing.assert_allclose(
            a * (a / p) ** (2 / 3) * np.sqrt(network.slope) / network.manning_n, q, rtol=1e-10
        )
        np.testing.assert_allclose(state.shear_pa, 9810 * a / p * network.slope)
    assert np.median(state.shear_pa) == pytest.approx(104.36, abs=0.01)


def test_domain_and_dry_flow(sections, network):
    state = sections.field(network, 0)
    for a in (state.depth_m, state.radius_m, state.velocity_m_s, state.shear_pa):
        np.testing.assert_array_equal(a, 0)
    with pytest.raises(ValueError, match="nonnegative"):
        sections.field(network, -1)
    with pytest.raises(ValueError, match="Wingdam reaches"):
        sections.field(replace(network, start=network.start + 1, end=network.end + 1), 1)
    with pytest.raises(ValueError, match="width proxy"):
        sections.field(replace(network, width_m=network.width_m * 1.1), 1)
