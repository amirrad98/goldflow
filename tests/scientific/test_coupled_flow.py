"""Controlled projections from cell-resolved shear into GoldFlow."""

from dataclasses import replace

import numpy as np
import pytest

from goldflow.core.models import DrainageNetwork
from goldflow.hydrology import RHO, G
from goldflow.hydrology.unstructured import aggregate_cells, bottom_stress, import_fields


def one():
    return DrainageNetwork(
        np.array([[0.0, 0.0]]),
        np.array([[10.0, 0.0]]),
        np.array([-1]),
        np.array([0.01]),
        np.array([5.0]),
        np.array([0.04]),
        np.array([1.0]),
        np.zeros(1),
    )


def test_manning_drag_and_angled_velocity():
    h, n = 1.2, 0.034
    speed = h ** (2 / 3) * 0.008**0.5 / n
    assert bottom_stress(h, 0.6 * h * speed, 0.8 * h * speed, n) == pytest.approx(
        RHO * G * h * 0.008
    )
    assert bottom_stress(0, 1, 0, n) == 0
    with pytest.raises(ValueError):
        bottom_stress(-1, 0, 0, n)


def test_forward_transport_flux_and_separate_area_stress(tmp_path):
    # Three wet cells have signed unit discharges 1, 2, -0.5. Speeds 1, 2, .5 m/s.
    fields = aggregate_cells(
        one(), [0, 0, 0, 0], [10] * 4, [1, 1, 1, 0], [1, 2, -0.5, 0], [0] * 4, 2.5
    )
    row = fields.iloc[0]
    factor = RHO * G * 0.04**2
    assert row.shear_pa == pytest.approx(3 * factor)
    assert row.area_shear_pa == pytest.approx(5.25 / 3 * factor)
    assert row.velocity_m_s == pytest.approx(5 / 3)
    assert row.reverse_to_forward == pytest.approx(1 / 6)
    assert row.centroid_flux_proxy_m3_s == pytest.approx(2.5)
    file = tmp_path / "flows.csv"
    fields.to_csv(file, index=False)
    assert import_fields(file, one())[2.5].shear_pa[0] == pytest.approx(3 * factor)
    with pytest.raises(ValueError, match="exactly"):
        import_fields(file, replace(one(), start=np.array([[0.001, 0.0]])))
    with pytest.raises(ValueError, match="forward"):
        aggregate_cells(one(), [0], [1], [1], [-0.2], [0], 3)


def test_non_linear_shear_projection():
    from goldflow.core.config import ParticleConfig
    from goldflow.particles.mixing import flux_mixed_rates
    from goldflow.particles.physics import critical_shear, restart_rate

    p = ParticleConfig(diameters_mm=[3.0])
    tau = critical_shear(0.003, 19320)
    # Mean stress 25 Pa would lock all grains. Half the through-flow is at 40 Pa.
    a, f = flux_mixed_rates(
        p, 1, [0, 0, 0], [1.0, 1.0, 1.0], [0.8, 0.8, 0.8], [1.0, 1.0, -1.0], [10, 40, 90]
    )
    assert f[0, 0] == 0.5
    assert a.speed[0, 0] > 0
    assert a.restart[0, 0] == pytest.approx(0.5 * restart_rate(40 / tau))
    assert restart_rate(25 / tau) == 0
    with pytest.raises(ValueError):
        flux_mixed_rates(p, 1, [0], [1], [0.8], [-1], [90])


def test_separate_skin_threshold_and_suspension_velocity():
    """Hold turbulence constant when skin drag changes, except below pickup."""
    from goldflow.core.models import State
    from goldflow.particles import critical_shear
    from goldflow.particles.physics import point_rates

    d = np.array([0.0005])
    settling = np.array([0.15])
    tau_c = critical_shear(d[0], 19320)
    stress = np.array([tau_c * 0.9, tau_c * 1.1, tau_c * 1.1])
    turbulence = np.array([100.0, 100.0, stress[2]])
    a = point_rates(
        np.ones(3), np.ones(3), stress, d, 19320, settling, suspension_shear_pa=turbulence
    )
    # Large eddies alone cannot pick up a grain in the subcritical case.
    assert a.speed[0, 0] == a.restart[0, 0] == 0
    assert a.mode[0, 1] == State.SUSPENDED
    assert a.mode[0, 2] == State.BEDLOAD
    assert a.restart[0, 1] == pytest.approx(a.restart[0, 2])
    b = point_rates(np.ones(3), np.ones(3), stress, d, 19320, settling)
    assert b.speed[0, 2] == a.speed[0, 2]
    with pytest.raises(ValueError):
        point_rates(
            np.ones(3), np.ones(3), stress, d, 19320, settling, suspension_shear_pa=-turbulence
        )
