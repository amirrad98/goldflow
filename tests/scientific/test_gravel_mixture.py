"""Independent limits of the gravel mixture, water properties and mesh transfer."""

from math import log

import numpy as np
import pandas as pd
import pytest
from rasterio.transform import from_origin
from scipy.integrate import quad

from goldflow.core.config import ParticleConfig
from goldflow.particles import critical_shear, settling_velocity
from goldflow.particles.physics import point_rates
from goldflow.particles.storage import pore_fraction
from goldflow.particles.texture import ContactTexture, PatchSampler, SurfaceClass
from goldflow.terrain.footprint import triangle_means

PEBBLES = SurfaceClass(fraction_column="small", lower_m=0.004, upper_m=0.064)
COBBLES = SurfaceClass(fraction_column="large", lower_m=0.064, upper_m=0.256)
FILL = SurfaceClass(fraction_column="closed")


def test_reach_mixture_and_inverse_cdf():
    # The two reach numbers and class order in the table are deliberately different.
    frame = pd.DataFrame({"large": [0.5, 0], "closed": [0.25, 1], "small": [0.25, 0]})
    profile = ContactTexture.read(frame, (PEBBLES, COBBLES, FILL))
    sampler = PatchSampler(profile, 3, reaches=[1, 0, 0])
    actual = sampler.sample([0, 1, 1, 2, 2, 1], [0.0, 0.0, 0.125, 0.25, 0.5, 0.75])
    np.testing.assert_allclose(actual, [0.0, 0.004, 0.016, 0.064, 0.128, 0.0])
    for u in [np.nan, -1, 1]:
        with pytest.raises(ValueError):
            sampler.sample([1], [u])
    for cells in ([-1], [3], [True, False, False], [0.5]):
        with pytest.raises(ValueError, match="integer indices"):
            sampler.sample(cells, np.zeros(len(cells)))
    assert sampler.sample([], []).shape == (0,)
    for n, mapping in [(3, None), (2, [1]), (2, [-1, 2]), (2, [1, 0.5])]:
        with pytest.raises(ValueError):
            PatchSampler(profile, n, mapping)


def test_mixture_entry_and_cover_use_the_same_opening():
    # Integrate on log(D) over each size class. Include both the closed fraction and the
    # nonlinear bias towards larger throats among the successful pore entries.
    profile = ContactTexture(classes=(PEBBLES, COBBLES, FILL), fractions=[(0.4, 0.4, 0.2)])
    d = 0.003
    n = 40000
    sampler = PatchSampler(profile, 1)
    host = sampler.sample(np.zeros(n, int), (np.arange(n) + 0.5) / n)
    p = np.zeros(n)
    p[host > 0] = pore_fraction(d, host[host > 0])

    def integral(k):
        def value(x):
            return float(pore_fraction(d, np.exp(x))) * np.exp(x) ** k

        return sum(
            0.4 * quad(value, log(a), log(b), epsabs=1e-12)[0] / log(b / a)
            for a, b in ((0.004, 0.064), (0.064, 0.256))
        )

    assert np.mean(p) == pytest.approx(integral(0), rel=1e-7)
    assert np.average(host, weights=p) == pytest.approx(integral(1) / integral(0), rel=1e-7)
    assert np.average(host, weights=p) > host[host > 0].mean()


def test_missing_and_invalid_grading_fails():
    for row in ((0, 0), (0.5, 0.49), (-0.1, 1.1), (1, np.nan), (1,)):
        with pytest.raises(ValueError):
            ContactTexture(classes=(PEBBLES, COBBLES), fractions=[row])
    with pytest.raises(ValueError, match="Duplicate"):
        ContactTexture(classes=(FILL, FILL), fractions=[(0.5, 0.5)])
    with pytest.raises(ValueError, match="Missing"):
        ContactTexture.read(pd.DataFrame({"large": [1]}), (PEBBLES,))
    for lo, hi in [(0, 1), (1, None), (None, 1), (2, 1), (1, np.inf)]:
        with pytest.raises(ValueError):
            SurfaceClass(fraction_column="a", lower_m=lo, upper_m=hi)


def test_thermal_threshold_and_fall_speed():
    d = np.array([0.00005, 0.001, 0.003])
    cold, warm = 1.67e-6, 1e-6
    for nu in (cold, warm):
        ratio = 19320 / 1000 - 1
        dstar = d * (9.81 * ratio / nu**2) ** (1 / 3)
        shields = 0.3 / (1 + 1.2 * dstar) + 0.055 * (1 - np.exp(-0.02 * dstar))
        np.testing.assert_allclose(critical_shear(d, 19320, nu=nu), shields * ratio * 9810 * d)
        expected = 0.8 * ratio * 9.81 * d**2 / (18 * nu + np.sqrt(0.75 * ratio * 9.81 * d**3))
        np.testing.assert_allclose(settling_velocity(d, 19320, 0.8, nu=nu), expected)
    assert (settling_velocity(d, 19320, nu=cold) < settling_velocity(d, 19320)).all()
    # Cold has a higher fine-grain threshold. Coarser material lies on a different
    # part of the Shields curve, so a single multiplier cannot work across sizes.
    t = critical_shear(d, 19320, nu=cold)
    ref = critical_shear(d, 19320)
    assert t[0] > ref[0] and t[-1] < ref[-1]
    mean = (t + ref) / 2

    def mobile(nu):
        f = point_rates(
            np.ones(3), np.ones(3), mean, d, 19320, settling_velocity(d, 19320, nu=nu), nu=nu
        )
        return np.diag(f.restart) > 0

    np.testing.assert_array_equal(mobile(cold), t < mean)
    np.testing.assert_array_equal(mobile(warm), ref < mean)
    for bad in [0, np.nan, -1, np.inf]:
        for law in [critical_shear, settling_velocity]:
            with pytest.raises(ValueError):
                law(d, 19320, nu=bad)
        with pytest.raises(ValueError):
            ParticleConfig(kinematic_viscosity_m2_s=bad)


def test_triangle_cell_averages_preserve_volume():
    tf = from_origin(100, 45, 2, 3)
    # The shared diagonal cuts two of four rectangular pixels in half.
    vertices = np.array([[(100, 45), (104, 45), (100, 39)], [(104, 45), (100, 39), (104, 39)]])
    z = np.array([[1, 3], [7, 17]])
    a = triangle_means(vertices, tf, [z, z == 1], batch=1)
    np.testing.assert_allclose(a, [[3, 0.5], [11, 0]])
    assert 12 * a[:, 0].sum() == pytest.approx(6 * z.sum())
    np.testing.assert_allclose(a, triangle_means(vertices[:, ::-1], tf, [z, z == 1]))
    damaged = np.ma.masked_equal(z, 17)
    np.testing.assert_allclose(triangle_means(vertices[:1], tf, [damaged]), [[3]])
    with pytest.raises(ValueError, match="Missing"):
        triangle_means(vertices, tf, [damaged])
    with pytest.raises(ValueError, match="outside"):
        triangle_means(vertices + 1, tf, [z])
    with pytest.raises(ValueError, match="Degenerate"):
        triangle_means(vertices[:, [0, 1, 1]], tf, [z])
    with pytest.raises(ValueError, match="aligned"):
        triangle_means(vertices, tf, [z, z[:1]])
