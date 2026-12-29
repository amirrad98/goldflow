"""Independent analytical, statistical and conservation checks. No field observations."""

import math
from dataclasses import replace

import numpy as np
import pytest

from goldflow import analysis, hydrology, particles, terrain
from goldflow.core.config import ParticleConfig, SimulationConfig
from goldflow.core.models import DrainageNetwork, State
from goldflow.data import metric


def flume(stress):
    """A 1 km rectangular flume, width 4 m, target depth 1 m and specified bed stress."""
    radius = 4 / 6
    slope = stress / (1000 * 9.81 * radius)
    q = 4 * radius ** (2 / 3) * math.sqrt(slope) / 0.035
    net = DrainageNetwork(
        np.array([[0.0, 0.0]]),
        np.array([[1000.0, 0.0]]),
        np.array([-1]),
        np.array([slope]),
        np.array([4.0]),
        np.array([0.035]),
        np.ones(1),
        np.zeros(1),
    )
    flow = hydrology.solve(net, q)
    assert flow.depth_m[0] == pytest.approx(1.0)
    assert flow.shear_pa[0] == pytest.approx(stress)
    assert flow.velocity_m_s[0] == pytest.approx(q / 4)
    return net, flow


def test_zero_flow_no_spurious_advection():
    net, _ = flume(10)
    field = hydrology.solve(net, 0.0)
    for value in (
        field.depth_m,
        field.shear_pa,
        field.radius_m,
        field.velocity_m_s,
        field.discharge_m3_s,
    ):
        np.testing.assert_array_equal(value, 0.0)
    cfg = ParticleConfig(count=1000, release_window_s=0, representative_mass_kg=None)
    r = particles.simulate(net, field, cfg, SimulationConfig(duration_seconds=30), 123)
    p = r.particles
    assert np.all(p.state == State.DEPOSITED)
    assert np.all(p.depositions == 1) and not p.remobilizations.any()
    assert not p.distance_m.any() and not p.motion_s.any()
    expected = 200 * 19320 * math.pi / 6 * sum((mm / 1000) ** 3 for mm in cfg.diameters_mm)
    assert r.deposited_mass_kg == pytest.approx(expected, rel=1e-12, abs=0)
    assert r.exited_mass_kg == 0


def test_selective_entrainment_in_constant_flow():
    # At 1.5 Pa, quartz 1 mm and gold 0.1 mm move. Gold 1 mm is subcritical.
    net, flow = flume(1.5)

    def move(density, mm):
        cfg = ParticleConfig(
            count=100, diameters_mm=[mm], density_kg_m3=density, release_window_s=0
        )
        r = particles.simulate(net, flow, cfg, SimulationConfig(duration_seconds=5), 9)
        return r.particles.distance_m.mean()

    assert move(19320, 1.0) == 0
    assert move(2650, 1.0) > 0
    assert move(19320, 0.1) > 0


@pytest.mark.parametrize("step", [0.5, 80.0])
def test_first_deposition_survival(step):
    # Bedload, no traps or restart. P(no deposition by t) = exp(-lambda*t).
    # For 1 mm gold D* follows directly from density and kinematic viscosity.
    net, flow = flume(10.0)
    dstar = 0.001 * (18.32 * 9.81 / 1e-12) ** (1 / 3)
    theta = 0.30 / (1 + 1.2 * dstar) + 0.055 * (1 - math.exp(-0.02 * dstar))
    threshold = theta * 18320 * 9.81 * 0.001
    rate = 0.012 * math.sqrt(threshold / 10.0)
    expected = math.exp(-80 * rate)
    cfg = ParticleConfig(count=5000, diameters_mm=[1.0], release_window_s=0)
    sim = SimulationConfig(duration_seconds=80, timestep_seconds=step, remobilization=False)
    r = particles.simulate(net, flow, cfg, sim, 42)
    observed = np.mean(r.particles.state == State.BEDLOAD)
    assert abs(observed - expected) < 5 * math.sqrt(expected * (1 - expected) / cfg.count)
    assert np.all(r.particles.depositions <= 1)
    assert not r.particles.remobilizations.any()


def test_sampling_does_not_alter_transport():
    net, flow = flume(20.0)
    cfg = ParticleConfig(count=1000, release_window_s=2)

    def sample(frames):
        settings = SimulationConfig(duration_seconds=45.75, timestep_seconds=0.5, frames=frames)
        return particles.simulate(net, flow, cfg, settings, 120)

    a, b = sample(2), sample(1000)
    np.testing.assert_array_equal(a.xy[-1], b.xy[-1])
    np.testing.assert_array_equal(a.states[-1], b.states[-1])
    np.testing.assert_array_equal(a.deposition_counts, b.deposition_counts)
    assert a.times_s[-1] == b.times_s[-1] == 45.75


def test_junction_and_boundary_budget():
    grid, net = terrain.synthetic()
    field = hydrology.solve(net, 30)
    for i in range(len(net.start)):
        parents = net.downstream == i
        if parents.any():
            assert field.discharge_m3_s[i] == pytest.approx(field.discharge_m3_s[parents].sum())
    # Extended duration and large dt exercise traversal of many reaches in a single step.
    cfg = ParticleConfig(count=1000, diameters_mm=[0.05], initial_offset_m=1, release_window_s=0)
    settings = SimulationConfig(duration_seconds=2000, timestep_seconds=2000, deposition=False)
    r = particles.simulate(net, field, cfg, settings, 117)
    assert np.all(r.particles.state == State.EXITED)
    for source in net.sources:
        path = terrain.profile(grid, net, source)
        length = path["distance_m"][-1]
        selected = r.particles.source == source
        assert selected.any()
        np.testing.assert_allclose(r.particles.distance_m[selected], length - 1)
        np.testing.assert_allclose(r.xy[-1, selected, 0], path["x"][-1])
        np.testing.assert_allclose(r.xy[-1, selected, 1], path["y"][-1])
    assert r.exited_mass_kg == pytest.approx(1.0)
    table = analysis.accumulate(net, r, grid.crs).reaches
    assert not table.relative.any() and not table.mass_kg.any()


def test_repeated_deposits_are_not_duplicate_mass():
    net, flow = flume(20.0)
    p = ParticleConfig(count=1000, release_window_s=0, diameters_mm=[1.0])
    sim = SimulationConfig(duration_seconds=500, timestep_seconds=4)
    r = particles.simulate(replace(net, trap=np.array([0.08])), flow, p, sim, 19)
    summary = analysis.summarize(r)
    table = analysis.accumulate(net, r, "LOCAL").reaches
    rest = (r.particles.state == State.TRAPPED) | (r.particles.state == State.DEPOSITED)
    assert summary["depositions"] > p.count and summary["remobilizations"] > 0
    assert table.depositions.sum() - table.remobilizations.sum() == rest.sum()
    assert table.mass_kg.sum() == pytest.approx(rest.sum() * 0.001)
    assert table.relative.sum() == pytest.approx(1.0)
    assert abs(summary["mass_error_kg"]) < 1e-12


@pytest.mark.parametrize("crs", ["EPSG:4326", "EPSG:2263"])
def test_reject_angles_and_feet(crs):
    with pytest.raises(ValueError, match="metre"):
        metric(crs)
