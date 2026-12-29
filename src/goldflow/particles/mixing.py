"""Bounding case for rapid exchange across local flow paths within a reach."""

import numpy as np

from goldflow.core.config import ParticleConfig
from goldflow.core.models import State

from .physics import Rates, point_rates, settling_velocity


def flux_mixed_rates(
    params: ParticleConfig, n_reaches: int, reach, area, depth, downstream_velocity, stress
):
    """Average nonlinear local responses with forward discharge weights.

    A limit of rapid lateral sampling, unsuitable as a unique model of bedload paths.
    Transport mode is the one contributing more to the effective downstream speed.
    Returns rates and fraction of forward weight mobile in each size and reach.
    """
    reach, area, depth, u, stress = (
        np.asarray(a) for a in (reach, area, depth, downstream_velocity, stress)
    )
    if (
        reach.dtype.kind not in "iu"
        or reach.ndim != 1
        or (reach >= n_reaches).any()
        or (reach < 0).any()
        or any(a.shape != reach.shape or not np.isfinite(a).all() for a in (area, depth, u, stress))
        or (area <= 0).any()
        or (depth <= 0).any()
        or (stress < 0).any()
    ):
        raise ValueError("Expected aligned wet cells, stress, speed and reach indices")
    w = area * depth * np.maximum(u, 0)
    total = np.bincount(reach, weights=w, minlength=n_reaches)
    if (total <= 0).any():
        raise ValueError("Each reach needs through-flow")

    def mean(a):
        return (
            np.array([np.bincount(reach, weights=w * ar, minlength=n_reaches) for ar in a]) / total
        )

    d = np.asarray(params.diameters_mm) * 0.001
    nu = params.kinematic_viscosity_m2_s
    fall = settling_velocity(d, params.density_kg_m3, params.shape_factor, nu=nu)
    if params.settling_m_s is not None:
        fall.fill(params.settling_m_s)
    rates = point_rates(depth, u, stress, d, params.density_kg_m3, fall, nu=nu)
    speed = mean(rates.speed)
    suspended = mean(rates.speed * (rates.mode == State.SUSPENDED))
    mode = np.where(suspended > 0.5 * speed, State.SUSPENDED, State.BEDLOAD)
    return Rates(mode, speed, mean(rates.stop), mean(rates.restart), mean(rates.uncover)), mean(
        rates.speed > 0
    )
