"""Analytic checks independent of the synthetic terrain fixture."""

from dataclasses import replace

import numpy as np
import pytest

from goldflow.core.config import ParticleConfig, SimulationConfig
from goldflow.core.models import DrainageNetwork, State
from goldflow.hydrology import solve
from goldflow.particles import critical_shear, settling_velocity, simulate


@pytest.fixture
def reaches():
    # Three 5 m reaches with an elbow, projected coordinates.
    xy = np.array([[0.0, 0.0], [3.0, 4.0], [3.0, 9.0], [8.0, 9.0]]) + [555000.0, 5312021.0]
    return DrainageNetwork(
        xy[:-1],
        xy[1:],
        np.array([1, 2, -1]),
        np.full(3, 0.01),
        np.full(3, 4.0),
        np.full(3, 0.04),
        np.ones(3),
        np.zeros(3),
    )


def test_manning_exact(reaches):
    # Width 4, depth 2, R=1, U=2.5 m/s, Q=20.
    h = solve(reaches, 20.0)
    np.testing.assert_allclose(h.depth_m, 2.0)
    np.testing.assert_allclose(h.radius_m, 1.0)
    np.testing.assert_allclose(h.velocity_m_s, 2.5)
    np.testing.assert_allclose(h.shear_pa, 98.1)
    np.testing.assert_allclose(h.direction, [[0.6, 0.8], [0.0, 1.0], [1.0, 0.0]])


def test_invalid_inputs(reaches):
    with pytest.raises(ValueError, match="nonnegative"):
        solve(reaches, -0.01)
    with pytest.raises(ValueError, match="positive"):
        solve(replace(reaches, slope=np.zeros(3)), 1.0)
    with pytest.raises(ValueError, match="cycle"):
        solve(
            replace(
                reaches,
                end=np.vstack([reaches.end[:2], reaches.start[0]]),
                downstream=np.array([1, 2, 0]),
            ),
            1.0,
        )
    with pytest.raises(ValueError, match="Source"):
        simulate(
            reaches, solve(reaches, 1.0), ParticleConfig(initial_offset_m=5), SimulationConfig(), 1
        )


def test_physics():
    assert settling_velocity(1e-8, 2650.0) == pytest.approx(
        (1.65 * 9.81 * 1e-16) / (18e-6), rel=1e-6
    )
    d = np.array([0.00005, 0.0001, 0.0005, 0.001, 0.003])
    for fn in (critical_shear, settling_velocity):
        assert np.all(fn(d, 19320) > fn(d, 2650))
        assert (np.diff(fn(d, 19320)) > 0).all()
    assert settling_velocity(0.0005, 19320, 0.5) == pytest.approx(
        0.5 * settling_velocity(0.0005, 19320)
    )


def test_substep_crossing_and_exit(reaches):
    # With deposition off, fine grains should reach the outlet in a single step.
    cfg = ParticleConfig(
        count=3,
        release_window_s=0,
        diameters_mm=[0.05],
        initial_offset_m=1.0,
        representative_mass_kg=None,
    )
    h = solve(reaches, 20.0)
    sim = SimulationConfig(timestep_seconds=12, duration_seconds=12, deposition=False)
    r = simulate(reaches, h, cfg, sim, 42)
    p = r.particles
    np.testing.assert_allclose(p.distance_m, 14.0)
    assert (p.motion_s < 12.0).all()
    assert (p.state == State.EXITED).all()
    np.testing.assert_allclose(r.xy[-1] - reaches.end[-1], 0.0)
    assert r.exited_mass_kg == pytest.approx(3 * 19320 * np.pi * (5e-5) ** 3 / 6, rel=1e-12, abs=0)
    np.testing.assert_array_equal(r.states[0], State.UNRELEASED)


def test_pulse_reentrainment_and_trapping(reaches):
    dry, wet = solve(reaches, 0), solve(reaches, 20)
    cfg = ParticleConfig(count=500, release_window_s=0, diameters_mm=[0.05])
    sim = SimulationConfig(duration_seconds=12.5)

    def pulse(t):
        return dry if t < 2 or t >= 6 else wet

    r = simulate(reaches, pulse, cfg, sim, 43)
    np.testing.assert_array_equal(r.states[2], State.DEPOSITED)
    np.testing.assert_array_equal(r.states[-1], State.DEPOSITED)
    assert r.times_s[-1] == 12.5
    assert r.remobilization_counts.sum() == r.particles.remobilizations.sum() > 400
    assert r.deposition_counts.sum() == cfg.count + r.remobilization_counts.sum()
    assert np.all(r.particles.motion_s <= 4 + 1e-12)
    assert abs(r.diagnostics["mass_error_kg"]) < 1e-12
    trapped = simulate(
        replace(reaches, trap=np.ones(3)),
        pulse,
        cfg,
        sim.model_copy(update={"remobilization": False}),
        43,
    )
    np.testing.assert_array_equal(trapped.states[-1], State.TRAPPED)
    np.testing.assert_array_equal(trapped.particles.distance_m, 0)


def test_repeatability_partial_release_and_mass(reaches):
    h = solve(reaches, 1)
    cfg = ParticleConfig(count=1000, release_window_s=15)
    sim = SimulationConfig(duration_seconds=10, timestep_seconds=0.3)
    r = simulate(reaches, h, cfg, sim, 5)
    repeat = simulate(reaches, h, cfg, sim, 5)
    np.testing.assert_array_equal(r.xy, repeat.xy)
    np.testing.assert_array_equal(r.states, repeat.states)
    assert 0 < r.diagnostics["unreleased_mass_kg"] < 1
    assert abs(r.diagnostics["mass_error_kg"]) < 1e-12
    assert r.times_s[-1] == 10
    assert (np.diff(r.times_s) > 0).all()
