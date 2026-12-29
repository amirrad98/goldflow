"""Independent SI, geometry and multi-flood checks for the optional bed storage model."""

from math import exp, pi, sqrt

import numpy as np
import pytest

from goldflow.core.config import ParticleConfig
from goldflow.core.models import DrainageNetwork, State
from goldflow.hydrology import solve
from goldflow.particles.storage import (
    BedParameters,
    RockPocket,
    pore_fraction,
    scour_scale_m,
    simulate_storage,
)
from goldflow.particles.texture import ContactTexture, SurfaceClass

D50 = 0.064
STRESS_UNIT = (2650 - 1000) * 9.81 * D50


def test_event_depth_units_and_bounds():
    # Bigelow (2005) Eq. 2: 1/lambda in cm. The factor 100 converts cm to m.
    theta = np.array([0, 0.030, 0.031, 0.033, 0.035, 0.045, 0.10, 0.103, 0.5])
    result = scour_scale_m(theta * STRESS_UNIT, D50)
    expected = np.array(
        [
            weight * exp(1.52 * min(t, 0.1) / 0.045) / 3.33 / 100
            for t, weight in zip(theta, [0, 0, 0, 0.5, 1, 1, 1, 1, 1])
        ]
    )
    np.testing.assert_allclose(result, expected, atol=1e-14)
    np.testing.assert_allclose(
        scour_scale_m(theta * STRESS_UNIT / 2, D50 / 2), expected, atol=1e-14
    )


def test_triangle_aperture_limits():
    # Unit equilateral triangle, three 60 degree sectors of radius 1/2.
    # The largest passable sphere just touches all three framework grains.
    ratio = np.array([1e-10, 0.01, 0.05, 0.1, 0.151, 0.155, 0.5, 1.0])
    area = pore_fraction(D50 * ratio, D50)
    assert area[0] == pytest.approx(1 - pi / (2 * sqrt(3)), abs=1e-8)
    assert np.all(np.diff(area[:6]) < 0)
    assert area[4] > 0
    np.testing.assert_array_equal(area[5:], 0)
    np.testing.assert_allclose(pore_fraction(D50 * ratio * 2, D50 * 2), area, atol=1e-12)


def pocket(**options):
    values = {
        "reach": 0,
        "opening_fraction": 1.0,
        "aperture_m": 0.01,
        "depth_m": 0.02,
        "shear_fraction": 0.0,
        "mantle_m": 0.0,
        "evidence": "controlled flume",
    }
    return RockPocket(**(values | options))


def run_sequence(stresses, durations, bed, length=200.0, count=1500, nu=None):
    """Wide flume. Invert the desired shear to prescribe a consistent Manning discharge."""
    slope, width, n = 0.01, 10.0, 0.035
    net = DrainageNetwork(
        np.array([[0.0, 0.0]]),
        np.array([[length, 0.0]]),
        np.array([-1]),
        np.array([slope]),
        np.array([width]),
        np.array([n]),
        np.array([1.0]),
        np.array([0.0]),
    )

    def field(tau):
        radius = tau / (1000 * 9.81 * slope)
        h = width * radius / (width - 2 * radius)
        q = width * h * radius ** (2 / 3) * sqrt(slope) / n
        result = solve(net, q)
        assert result.shear_pa[0] == pytest.approx(tau)
        return result

    config = ParticleConfig(
        count=count, diameters_mm=[1.0], release_window_s=0.0, representative_mass_kg=None
    )
    return simulate_storage(
        net, [field(t) for t in stresses], durations, config, bed, 42, viscosities_m2_s=nu
    )


def test_only_viscosity_changes_threshold_in_constant_water():
    from goldflow.particles import critical_shear, settling_velocity

    a, b = 1e-6, 1.67e-6
    tau = np.array([critical_shear(0.001, 19320, nu=v) for v in (a, b)])
    assert tau[0] > tau[1]
    bed = BedParameters(host_d50_m=D50, open_fraction=0, layers=1)

    def trial(series):
        return run_sequence([tau.mean()] * 3, [300, 300, 300], bed, nu=series)

    old = trial(None)
    steady = trial([a, a, a])
    switched = trial([a, b, a])
    np.testing.assert_array_equal(old.distance_m, steady.distance_m)
    assert not steady.distance_m.any()
    assert not switched.distance_m[0].any() and switched.distance_m[1].sum() > 0
    np.testing.assert_array_equal(switched.distance_m[1], switched.distance_m[2])
    np.testing.assert_allclose(
        switched.particles.settling_m_s,
        settling_velocity(0.001, 19320, switched.particles.shape_factor, nu=a),
    )
    for invalid in [[a, b], [0, 0, 0], [np.nan, a, b]]:
        with pytest.raises(ValueError, match="viscosity"):
            trial(invalid)


def test_stationary_grains_do_not_sample_new_traps():
    # Dry and subcritical intervals cannot repeatedly bury initially immobile grains.
    bed = BedParameters(host_d50_m=D50, open_fraction=1.0, layers=1.0, pockets=(pocket(),))
    out = run_sequence([0, 1, 0, 2], [120] * 4, bed)
    for series in (
        out.rock,
        out.cover_m,
        out.distance_m,
        out.burials,
        out.exposures,
        out.remobilizations,
    ):
        assert not series.any()
    assert np.all(out.states == State.DEPOSITED)
    np.testing.assert_array_equal(out.depositions[-1], out.depositions[0])


def test_constant_or_closed_contact_preserves_legacy_events():
    solid = SurfaceClass(fraction_column="filled")
    d = SurfaceClass(fraction_column="host", lower_m=D50, upper_m=D50)

    def trial(openings, texture=None):
        bed = BedParameters(host_d50_m=D50, open_fraction=openings, layers=1, texture=texture)
        return run_sequence([18, 0, 80, 0], [10, 25, 60, 60], bed)

    for v, cls in [(1, d), (0, solid)]:
        standard = trial(v)
        other = trial(1, ContactTexture(classes=(cls,), fractions=[(1,)]))
        for name in ("entries", "cover_m", "remobilizations", "distance_m", "states"):
            np.testing.assert_array_equal(getattr(other, name), getattr(standard, name))
        assert bool(other.entries.any()) == bool(v)


def test_contact_grain_sets_layer_spacing_and_cover():
    hosts = [0.032, 0.096]
    profile = ContactTexture(
        classes=tuple(SurfaceClass(fraction_column=str(x), lower_m=x, upper_m=x) for x in hosts),
        fractions=[(0.5, 0.5)],
    )
    bed = BedParameters(host_d50_m=D50, layers=1, open_fraction=1, texture=profile)
    a = run_sequence([18, 0], [10, 60], bed, count=5000)
    h = np.unique(a.cover_m[1, a.entries[1] > 0])
    np.testing.assert_allclose(h, np.sqrt(2 / 3) * np.array(hosts))


def test_repeated_floods_and_pore_storage():
    # 18 Pa mobilizes exposed 1 mm gold while 64 mm gravel remains stable.
    # At 120 Pa scour can reach particles sheltered in gravel.
    bed = BedParameters(host_d50_m=D50, open_fraction=1.0, layers=1.0)

    def trial():
        return run_sequence([18, 0, 18, 0, 120, 0], [10, 40, 15, 80, 180, 20], bed, count=4000)

    a, b = trial(), trial()
    assert not a.rock.any()
    assert np.isfinite(a.cover_m).all() and (a.cover_m >= 0).all()
    assert (np.diff(a.distance_m, axis=0) >= -1e-9).all()
    for seq in (a.burials, a.exposures, a.depositions, a.remobilizations):
        assert (np.diff(seq, axis=0) >= 0).all()
    for key in ("states", "distance_m", "cover_m", "burials", "exposures"):
        np.testing.assert_array_equal(getattr(a, key), getattr(b, key))
    buried = a.cover_m[1] > 0
    assert 0 < buried.sum() < a.states.shape[1]
    np.testing.assert_array_equal(a.cover_m[1, buried], a.cover_m[3, buried])
    np.testing.assert_array_equal(a.distance_m[1, buried], a.distance_m[3, buried])
    assert (a.distance_m[3, ~buried] > a.distance_m[1, ~buried]).any()
    assert (a.exposures[4, buried] > a.exposures[3, buried]).any()
    assert (a.distance_m[4, buried] > a.distance_m[3, buried]).any()
    assert np.all(a.exposures <= a.burials)


def test_rock_retention_requires_accessible_slot():
    def trial(slot):
        bed = BedParameters(host_d50_m=D50, open_fraction=0.0, layers=1.0, pockets=(slot,))
        return run_sequence([18, 0, 120, 0], [10, 60, 20, 60], bed)

    out = trial(pocket())
    caught = out.rock[1].astype(bool)
    assert caught.any()
    assert np.all(out.rock[-1, caught])
    np.testing.assert_array_equal(out.distance_m[-1, caught], out.distance_m[1, caught])
    for obstruction in ({"aperture_m": 0.0009}, {"depth_m": 0.0005}):
        assert not trial(pocket(**obstruction)).rock.any()
    exposed = trial(pocket(shear_fraction=1.0))
    assert (exposed.distance_m[2] > exposed.distance_m[1]).any()


def test_absorbing_outlet_preserves_individual_grain_mass():
    bed = BedParameters(host_d50_m=D50, open_fraction=0.0, layers=1.0)
    out = run_sequence([120, 0, 120], [60, 3600, 120], bed, length=2.0)
    exited = out.states[0] == State.EXITED
    assert exited.any()
    assert np.all(out.states[:, exited] == State.EXITED)
    np.testing.assert_allclose(out.distance_m[:, exited], 2.0)
    assert not out.cover_m[:, exited].any()
    np.testing.assert_array_equal(out.particles.state, out.states[-1])
    np.testing.assert_allclose(out.particles.mass_kg, 19320 * pi * 0.001**3 / 6, rtol=1e-12, atol=0)


def test_aperture_capture_and_conditional_washout():
    # Width available to 1 mm grain centres in a 2 mm aperture is 1/2.
    # Use a brief release, then stop, then apply 12 Pa to the slot for 8 s.
    slot = pocket(aperture_m=0.002, shear_fraction=0.1)
    bed = BedParameters(host_d50_m=(D50,), open_fraction=0, layers=1, pockets=(slot,))
    # Water remains over the opening during the subcritical interval.
    out = run_sequence([18, 1, 120], [0.01, 10, 8], bed, count=6000)
    caught = out.rock[1]
    assert abs(caught.mean() - 0.5) < 5 * sqrt(0.25 / len(caught))
    np.testing.assert_array_equal(out.captures - out.escapes, out.rock.astype(int))
    # Independent critical stress calculation for a 1 mm grain in water.
    dstar = 0.001 * (18.32 * 9.81 / 1e-12) ** (1 / 3)
    theta = 0.30 / (1 + 1.2 * dstar) + 0.055 * (1 - exp(-0.02 * dstar))
    critical = theta * 18320 * 9.81 * 0.001
    expected = 1 - exp(-0.06 * (12 / critical - 1) * 8)
    escaped = out.escapes[2] > out.escapes[1]
    assert abs(escaped[caught].mean() - expected) < 5 * sqrt(
        expected * (1 - expected) / caught.sum()
    )
    # A parcel might land in the same reach again. That breaks continuous residence.
    np.testing.assert_array_equal(out.persisted(1, 2)[caught], ~escaped[caught])


def test_mantle_closes_and_reopens_the_same_slots():
    bed = BedParameters(host_d50_m=D50, open_fraction=0, layers=1, pockets=(pocket(mantle_m=0.03),))
    # No exposed slots before the gravel-mobilizing peak. Each captured grain
    # stays inside the slot under a 3 cm cover, then the same peak exposes it.
    out = run_sequence([18, 1, 120, 1, 18, 120], [5, 5, 40, 30, 10, 20], bed, count=3000)
    assert not out.captures[1].any()
    caught = out.rock[2]
    assert caught.any()
    np.testing.assert_array_equal(out.cover_m[2, caught], 0.0)
    np.testing.assert_allclose(out.cover_m[3:5, caught], 0.03)
    np.testing.assert_array_equal(out.cover_m[5, caught], 0.0)
    assert out.persisted(2, -1)[caught].all()
    np.testing.assert_array_equal(out.exposures[5, caught] - out.exposures[2, caught], 1)
    np.testing.assert_array_equal(out.burials[5, caught] - out.burials[2, caught], 1)


def test_drying_is_distinct_from_refill_under_slow_water():
    bed = BedParameters(host_d50_m=D50, open_fraction=0, layers=1, pockets=(pocket(mantle_m=0.03),))
    t = run_sequence([120, 0, 0, 1], [30, 30, 30, 30], bed, count=3000)
    caught = t.rock[0]
    assert caught.any()
    np.testing.assert_array_equal(t.captures[:3], np.tile(t.captures[0], (3, 1)))
    np.testing.assert_array_equal(t.cover_m[:3, caught], 0)
    np.testing.assert_allclose(t.cover_m[3, caught], 0.03)
    np.testing.assert_array_equal(t.burials[3, caught], 1)


def test_reject_unmatched_reach_or_time_inputs():
    bed = BedParameters(host_d50_m=D50, open_fraction=0, layers=1)
    with pytest.raises(ValueError):
        run_sequence([18, 120], [8], bed)
    with pytest.raises(ValueError):
        run_sequence([120], [-1], bed)
    with pytest.raises(ValueError):
        run_sequence([120], [8], bed.model_copy(update={"host_d50_m": (D50, D50)}))
    with pytest.raises(ValueError):
        run_sequence([120], [8], bed.model_copy(update={"pockets": (pocket(reach=1),)}))


def test_lift_reduces_the_relative_pivot_barrier():
    # At a common lift/drag ratio of 1, cot(30°)=sqrt(3), cot(60°)=1/sqrt(3).
    args = {"pivot_deg": 60, "reference_pivot_deg": 30}
    assert pocket(**args, lift_drag_ratio=1).resistance == pytest.approx(sqrt(3))
    assert pocket(**args, lift_drag_ratio=1e9).resistance == pytest.approx(1)
    assert pocket(**args, lift_drag_ratio=0).resistance == pytest.approx(3)
    with pytest.raises(ValueError, match="paired pivot angles"):
        pocket(lift_drag_ratio=1)
    with pytest.raises(ValueError):
        pocket(**args, lift_drag_ratio=-1)


def test_slot_pivot_torque_and_cover_floor():
    # tan(60 deg)/tan(30 deg) = 3, so 18 Pa moves free 1 mm gold
    # but is below its sheltered pivot threshold of about 22.4 Pa.
    slot = pocket(shear_fraction=1.0, pivot_deg=60, reference_pivot_deg=30)
    assert slot.resistance == pytest.approx(3)
    for bad in (
        {"pivot_deg": 45},
        {"reference_pivot_deg": 10},
        {"pivot_deg": 10, "reference_pivot_deg": 20},
        {"pivot_deg": 90},
    ):
        with pytest.raises(ValueError):
            pocket(**bad)
    bed = BedParameters(host_d50_m=D50, open_fraction=0, layers=1, pockets=(slot,))
    out = run_sequence([18, 18, 120], [45, 90, 180], bed)
    ids = out.rock[0]
    assert ids.any() and np.all(out.persisted(0, 1)[ids])
    assert (out.escapes[2, ids] > 0).all()
    # Five cm of ideal pore ingress cannot pass through a rim covered by only 1 cm of gravel.
    layer = BedParameters(
        host_d50_m=D50, open_fraction=1, layers=1, pockets=(pocket(mantle_m=0.01),)
    )
    thin = run_sequence([18, 0], [30, 30], layer)
    assert not thin.entries.any() and np.max(thin.cover_m) <= 0.01
