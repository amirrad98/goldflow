"""Steady uniform rectangular reaches in SI units."""

import numpy as np
from scipy.optimize import brentq

from goldflow.core.models import DrainageNetwork, HydraulicField

RHO = 1000.0  # fresh water, kg/m³
G = 9.81  # m/s²


def validate_network(network: DrainageNetwork) -> None:
    """Reject unphysical geometry, disconnected joins and downstream cycles."""
    n = len(network.start)
    if not n or network.start.shape != (n, 2) or network.end.shape != (n, 2):
        raise ValueError("Expected one or more pairs of XY endpoints")
    for arr in (network.length_m, network.width_m, network.slope, network.manning_n):
        if arr.shape != (n,) or not np.all(np.isfinite(arr) & (arr > 0)):
            raise ValueError("Every reach needs positive finite length, width, slope and roughness")
    for arr in (network.discharge_fraction, network.trap):
        if arr.shape != (n,) or not np.all((arr >= 0) & (arr <= 1)):
            raise ValueError("Flow fractions and trap potentials must lie in [0,1]")
    nxt = network.downstream
    if nxt.shape != (n,) or nxt.dtype.kind != "i" or not np.all((nxt >= -1) & (nxt < n)):
        raise ValueError("Expected downstream indices, with -1 for outlets")
    joins = nxt >= 0
    if not np.allclose(network.end[joins], network.start[nxt[joins]], rtol=0, atol=1e-5):
        raise ValueError("Reach endpoints must coincide at a join")
    # Topological removal avoids recursion on long raster-derived paths.
    parents = np.bincount(nxt[joins], minlength=n)
    incoming = np.bincount(nxt[joins], weights=network.discharge_fraction[joins], minlength=n)
    if not np.allclose(
        incoming[parents > 0], network.discharge_fraction[parents > 0], rtol=1e-6, atol=1e-10
    ):
        raise ValueError("Discharge fractions must balance at every junction")
    queue = list(np.flatnonzero(parents == 0))
    for i in queue:
        j = nxt[i]
        if j >= 0:
            parents[j] -= 1
            if not parents[j]:
                queue.append(j)
    if len(queue) != n:
        raise ValueError("Downstream cycle")
    if not np.isclose(network.discharge_fraction[~joins].sum(), 1.0):
        raise ValueError("Outlet fractions must sum to one")


def _normal_depth(q: float, b: float, slope: float, roughness: float) -> float:
    if q == 0:
        return 0.0
    target = q * roughness / (b * slope**0.5)

    def residual(h):
        return h * (b * h / (b + 2 * h)) ** (2 / 3) - target

    # At h >= b, hydraulic radius >= b/3. Thus the upper bound brackets normal depth.
    return brentq(residual, 0.0, max(b, 2 * target / (b / 3) ** (2 / 3)), xtol=1e-14)


def solve(network: DrainageNetwork, discharge_m3_s: float) -> HydraulicField:
    """Solve Manning's equation for prescribed outlet flow and reach flow fractions."""
    validate_network(network)
    if not np.isfinite(discharge_m3_s) or discharge_m3_s < 0:
        raise ValueError("Outlet flow must be finite and nonnegative")
    q = discharge_m3_s * network.discharge_fraction
    b = network.width_m
    h = np.array([_normal_depth(*args) for args in zip(q, b, network.slope, network.manning_n)])
    radius = b * h / (b + 2 * h)
    velocity = np.divide(q, b * h, out=np.zeros_like(h), where=h > 0)
    shear = RHO * G * radius * network.slope
    direction = (network.end - network.start) / network.length_m[:, None]
    return HydraulicField(h, velocity, q, shear, radius, direction)
