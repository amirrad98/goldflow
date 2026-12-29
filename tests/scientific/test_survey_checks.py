"""Check the separation of water properties, local landing texture and reach scour."""

from hashlib import sha256

import numpy as np
import pandas as pd
import pytest
from rasterio.transform import Affine

from goldflow.core.config import Config, ParticleConfig
from goldflow.core.models import DrainageNetwork, State
from goldflow.cycles import CycleConfig, Experiment
from goldflow.hydrology import solve
from goldflow.mesh_cycles import trajectories
from goldflow.particles import critical_shear, settling_velocity
from goldflow.particles.storage import BedParameters, shields, simulate_storage
from goldflow.particles.texture import ContactTexture, SurfaceClass
from goldflow.terrain.footprint import triangle_means


def test_rotated_raster_support_distinguishes_roundoff_from_a_real_overhang():
    """An exact map edge can invert to a slightly negative pixel coordinate."""
    c, s = np.cos(np.deg2rad(5)), np.sin(np.deg2rad(5))
    origin = np.array([569500.2, 5878500.9])
    col, row = np.array([0.3 * c, 0.3 * s]), np.array([0.2 * s, -0.2 * c])
    transform = Affine(col[0], row[0], origin[0], col[1], row[1], origin[1])
    grid = np.array([[2, 5], [3, np.nan]])
    triangle = np.array([origin, origin + 2 * row, origin + 2 * col])
    # The far pixel only touches the diagonal and contributes zero area.
    np.testing.assert_allclose(triangle_means([triangle], transform, [grid]), [[3.0]])
    triangle[2] -= 1e-5 * row
    with pytest.raises(ValueError, match="outside"):
        triangle_means([triangle], transform, [grid])


@pytest.mark.parametrize("linear", [False, True])
def test_one_archived_discharge_can_have_two_mobility_thresholds(tmp_path, linear):
    """A cache keyed on discharge alone would either exit too early or never move."""
    warm, cold = 1e-6, 1.67e-6
    thresholds = [critical_shear(0.001, 19320, nu=v) for v in (warm, cold)]
    tau = np.mean(thresholds)
    assert thresholds[0] > tau > thresholds[1]
    net = DrainageNetwork(
        np.array([[0, 0.5]]),
        np.array([[1, 0.5]]),
        np.array([-1]),
        np.array([tau / 9810]),
        np.ones(1),
        np.array([np.sqrt(tau / 9810)]),
        np.ones(1),
        np.zeros(1),
    )
    fields = tmp_path / "fields.csv"
    pd.DataFrame(
        {
            "discharge_m3_s": [1.0],
            "reach": 0,
            "x0": 0,
            "y0": 0.5,
            "x1": 1,
            "y1": 0.5,
            "depth_m": 1,
            "velocity_m_s": 1,
            "shear_pa": tau,
        }
    ).to_csv(fields, index=False)
    # The two outer squares are upstream and downstream pads for the inlet and outlet.
    points = np.array([(x, y) for x in (-1, 0, 1, 2) for y in (0, 1)], float)
    cells = np.array([[0, 2, 3], [0, 3, 1], [2, 4, 5], [2, 5, 3], [4, 6, 7], [4, 7, 5]])
    path = tmp_path / "cells.npz"
    h = np.ones((1, 6))
    np.savez(
        path,
        origin=np.zeros(2),
        xy=points,
        cells=cells,
        r=np.zeros(6, int),
        s=points[cells, 0].mean(axis=1),
        length=1.0,
        active=h > 0,
        q=[1.0],
        h=h,
        hu=h,
        hv=h * 0,
        tau=tau * h,
        crs="EPSG:3157",
        reach_fields_sha256=sha256(fields.read_bytes().replace(b"\r\n", b"\n")).hexdigest(),
    )
    config = CycleConfig(
        base_config="flume",
        host_profile="host",
        station="lab",
        daily_file="flow",
        start_date="2000-01-01",
        end_date="2000-01-03",
        anchor_date="2000-01-01",
        release_window_s=0,
        hydraulic_file=fields,
        open_fraction=0,
        layers=1,
        blocks=2,
    )
    grain = ParticleConfig(count=32, diameters_mm=[1], settling_m_s=0.12 if linear else None)
    base = Config(project={"mode": "synthetic"}, particles=grain)
    days = pd.DataFrame(
        {
            "date": pd.date_range(config.start_date, periods=3),
            "q_m3_s": 1,
            "nu_m2_s": [warm, cold, warm],
        }
    )
    bed = BedParameters(host_d50_m=0.064, open_fraction=0, layers=1)
    exp = Experiment(config, base, net, days, bed, "EPSG:3157")
    _, planar, replay = next(trajectories(exp, path, tmp_path, 1, linear_stress=linear))
    t = planar.trace
    np.testing.assert_array_equal(t.states[0], State.DEPOSITED)
    np.testing.assert_array_equal(t.states[1:], State.EXITED)
    np.testing.assert_allclose(t.distance_m[1:], 1)
    speed = grain.settling_m_s or settling_velocity(0.001, 19320, grain.shape_factor, nu=warm)
    np.testing.assert_allclose(t.particles.settling_m_s, speed)
    np.testing.assert_allclose(replay.daily().nu_m2_s, [warm, cold, warm] * 2)


def test_patch_sizes_change_entry_depth_without_changing_the_scour_datum():
    """At a common arrest point, closure affects entry while scour follows the reach median."""
    net = DrainageNetwork(
        np.array([[0, 0], [1, 0]]),
        np.array([[1, 0], [2, 0]]),
        np.array([1, -1]),
        np.array([0.03, 0.01]),
        np.array([1, 5]),
        np.full(2, 0.04),
        np.ones(2),
        np.zeros(2),
    )
    water = solve(net, 1.5)
    assert water.shear_pa[0] > critical_shear(0.003, 19320) > water.shear_pa[1]
    p = ParticleConfig(count=1024, diameters_mm=[3], release_window_s=0)
    closed = SurfaceClass(fraction_column="closed")

    def run(d, stable_only=False):
        patch = SurfaceClass(fraction_column="open", lower_m=d, upper_m=d)
        texture = ContactTexture(classes=[closed, patch], fractions=[[1, 0], [0, 1]])
        bed = BedParameters(
            host_d50_m=(0.08, 0.08),
            open_fraction=1,
            layers=1,
            texture=texture,
            contact_factor=1e-12,
            require_stable_gravel=stable_only,
        )
        # Prescribe varying reach-scale scour on a continuously wet, locally quiet patch.
        return simulate_storage(
            net,
            [water] * 3,
            [200] * 3,
            p,
            bed,
            53,
            scour_shear_pa=[[0, 60], [0, 0], [0, 60]],
        )

    blocked, coarse = run(0.002), run(0.128)
    np.testing.assert_array_equal(coarse.reach, 1)
    np.testing.assert_array_equal(blocked.entries, 0)  # 3 mm grains cannot pass 2 mm hosts.
    assert 0 < coarse.entries[0].sum() < p.count
    np.testing.assert_array_equal(coarse.entries, np.tile(coarse.entries[0], (3, 1)))
    np.testing.assert_allclose(
        coarse.cover_m - blocked.cover_m, coarse.entries * 0.128 * np.sqrt(2 / 3), atol=1e-14
    )
    assert (blocked.cover_m[1] > 0).all()
    np.testing.assert_array_equal(blocked.cover_m[[0, 2]], 0)
    np.testing.assert_array_equal(coarse.cover_m[0], coarse.cover_m[2])

    # At this local stress, a 40 mm patch would move while the 80 mm median remains stable.
    # The optional stability gate should therefore close only the smaller openings.
    tau = water.shear_pa[1]
    assert shields(tau, 0.04) > 0.035 > shields(tau, 0.08)
    assert run(0.04).entries[0].sum() > 0
    np.testing.assert_array_equal(run(0.04, stable_only=True).entries, 0)
    np.testing.assert_array_equal(run(0.128, stable_only=True).entries, coarse.entries)
