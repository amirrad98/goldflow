"""Optional, site-specific widening experiment. These profiles have no submerged survey."""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from goldflow.core.models import DrainageNetwork, HydraulicField
from goldflow.hydrology import RHO, G, validate_network

SECTIONS = Path(__file__).resolve().parents[1] / "derived/cross_sections.csv"
LEVELS = np.array([0, 0.20, 0.35, 0.50, 0.75, 1.0, 1.5])


def _profiles(network):
    """Align the same seven-section rolling median as the rectangular +0.35 m baseline."""
    df = pd.read_csv(SECTIONS)
    xy = df[["x", "y"]].to_numpy()[::3]
    if (
        len(xy) != len(network.start) + 1
        or not np.allclose(xy[:-1], network.start, rtol=0, atol=1e-5)
        or not np.allclose(xy[1:], network.end, rtol=0, atol=1e-5)
    ):
        raise ValueError("Sections must match the Wingdam reaches in downstream order")
    columns = [f"span_{h:g}m" for h in LEVELS[1:]]
    med = df[columns].rolling(7, center=True, min_periods=4).median().to_numpy()
    # Two inner transects straddle each straight reach midpoint on the original station grid.
    spans = (med[1::3] + med[2::3]) / 2
    if not np.allclose(spans[:, 1], network.width_m, rtol=0, atol=1e-6):
        raise ValueError("Use the original +0.35 m Wingdam width proxy")
    if not np.all(np.isfinite(spans[:, 0]) & (spans[:, 0] > 0)):
        raise ValueError("No near-surface width proxy")
    widths = np.column_stack([spans[:, 0], spans])
    area = np.zeros_like(widths)
    perimeter = np.zeros_like(widths)
    perimeter[:, 0] = widths[:, 0]
    last = np.full(len(spans), LEVELS[-1])
    for j, dh in enumerate(np.diff(LEVELS)):
        w = widths[:, j]
        dw = widths[:, j + 1] - w
        # A^(5/3)/P^(2/3) must rise with h. Stop before the first ambiguous band.
        slope_ok = 5 * w * perimeter[:, j] > 2 * area[:, j] * np.hypot(2, dw / dh)
        stop = ~np.isfinite(dw) | (dw < 0) | ~slope_ok
        last[stop] = np.minimum(last[stop], LEVELS[j])
        dw = np.where(last <= LEVELS[j], 0.0, dw)
        widths[:, j + 1] = w + dw
        area[:, j + 1] = area[:, j] + dh * (w + 0.5 * dw)
        perimeter[:, j + 1] = perimeter[:, j] + np.hypot(2 * dh, dw)
    gradient = np.column_stack([np.diff(widths, axis=1) / np.diff(LEVELS), np.zeros(len(spans))])
    return widths, area, perimeter, gradient, last


def _at(profiles, h):
    widths, areas, perimeters, gradient, _ = profiles
    idx = (np.arange(len(h)), np.searchsorted(LEVELS, h, side="right") - 1)
    delta = h - LEVELS[idx[1]]
    dw = gradient[idx] * delta
    return (
        widths[idx] + dw,
        areas[idx] + delta * (widths[idx] + 0.5 * dw),
        perimeters[idx] + np.hypot(2 * delta, dw),
    )


def geometry(
    network: DrainageNetwork, depth_m: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return modeled top width (m), area (m²) and wetted perimeter (m), by reach."""
    h = np.asarray(depth_m, dtype=float)
    if h.shape != network.width_m.shape or not np.all(np.isfinite(h) & (h >= 0)):
        raise ValueError("Supply one finite, nonnegative depth per reach")
    return _at(_profiles(network), h)


def _depth_increment(w, a, p, k, target, upper):
    dp = np.hypot(2, k)

    def residual(d):
        area = a + d * (w + 0.5 * k * d)
        return area * (area / (p + dp * d)) ** (2 / 3) - target

    if residual(0.0) >= 0:
        return 0.0
    while residual(upper) < 0:
        upper *= 2
    return brentq(residual, 0.0, upper, xtol=1e-13)


def field(network: DrainageNetwork, discharge_m3_s: float) -> HydraulicField:
    """Solve uniform Manning flow using nested symmetric trapezoids and fixed reach slopes."""
    validate_network(network)
    if not np.isfinite(discharge_m3_s) or discharge_m3_s < 0:
        raise ValueError("Outlet flow must be finite and nonnegative")
    profiles = _profiles(network)
    widths, areas, perimeters, gradient, _ = profiles
    q = discharge_m3_s * network.discharge_fraction
    target = q * network.manning_n / np.sqrt(network.slope)
    conveyance = areas * (areas / perimeters) ** (2 / 3)
    h = np.zeros_like(target)
    for i in np.flatnonzero(target > 0):
        j = np.searchsorted(conveyance[i], target[i], side="left") - 1
        w, a, p, k = widths[i, j], areas[i, j], perimeters[i, j], gradient[i, j]
        upper = LEVELS[j + 1] - LEVELS[j] if j + 1 < len(LEVELS) else 1.0
        h[i] = LEVELS[j] + _depth_increment(w, a, p, k, target[i], upper)
    _, area, perimeter = _at(profiles, h)
    radius = area / perimeter
    u = np.divide(q, area, out=np.zeros_like(h), where=area > 0)
    return HydraulicField(
        h,
        u,
        q,
        RHO * G * radius * network.slope,
        radius,
        (network.end - network.start) / network.length_m[:, None],
    )
