"""Noncohesive sediment relations and illustrative rate closures, see docs/TRANSPORT.md."""

from dataclasses import dataclass

import numpy as np

from goldflow.core.models import DrainageNetwork, HydraulicField, State
from goldflow.hydrology import RHO, G

NU = 1e-6  # m²/s


def settling_velocity(diameter_m, density_kg_m3, shape_factor=1.0, *, nu=NU):
    """Ferguson–Church with an optional empirical fall-speed multiplier, m/s."""
    d = np.asarray(diameter_m)
    a = G * (np.asarray(density_kg_m3) / RHO - 1)
    if not np.isfinite(nu) or nu <= 0:
        raise ValueError("Kinematic viscosity must be positive and finite")
    return shape_factor * a * d**2 / (18 * nu + np.sqrt(0.75 * a * d**3))


def critical_shear(diameter_m, density_kg_m3, *, nu=NU):
    """Soulsby–Whitehouse critical shear stress, Pa."""
    d = np.asarray(diameter_m)
    excess = np.asarray(density_kg_m3) - RHO
    if not np.isfinite(nu) or nu <= 0:
        raise ValueError("Kinematic viscosity must be positive and finite")
    dstar = d * np.cbrt(G * excess / (RHO * nu**2))
    shields = 0.3 / (1 + 1.2 * dstar) - 0.055 * np.expm1(-0.02 * dstar)
    return shields * excess * G * d


@dataclass
class Rates:
    """Arrays indexed by grain class then reach."""

    mode: np.ndarray
    speed: np.ndarray
    stop: np.ndarray
    restart: np.ndarray
    uncover: np.ndarray


def restart_rate(shear_ratio):
    """Entrainment hazard in s⁻¹ given applied / critical grain shear."""
    return 0.06 * np.clip(shear_ratio - 1, 0.0, 10.0)


def rates(
    network: DrainageNetwork,
    field: HydraulicField,
    diameters: np.ndarray,
    density: float,
    settling: np.ndarray,
    *,
    nu=NU,
) -> Rates:
    for a in (
        field.shear_pa,
        field.depth_m,
        field.velocity_m_s,
        field.discharge_m3_s,
        field.radius_m,
    ):
        if a.shape != network.slope.shape or not np.all(np.isfinite(a) & (a >= 0)):
            raise ValueError("Hydraulic field requires finite nonnegative values per reach")
    return point_rates(
        field.depth_m,
        field.velocity_m_s,
        field.shear_pa,
        diameters,
        density,
        settling,
        network.trap,
        nu=nu,
    )


def point_rates(
    depth, u, tau, diameters, density, settling, trap=0.0, *, suspension_shear_pa=None, nu=NU
) -> Rates:
    """Use grain stress for mobility and, if supplied, total stress for suspension."""
    return grain_rates(
        depth,
        u,
        tau,
        diameters[:, None],
        density,
        settling[:, None],
        trap,
        suspension_shear_pa=suspension_shear_pa,
        nu=nu,
    )


def grain_rates(
    depth, u, tau, d, density, w, trap=0.0, *, suspension_shear_pa=None, nu=NU
) -> Rates:
    """Apply the same laws to broadcast arrays or paired grain and water samples."""
    turbulent = tau if suspension_shear_pa is None else np.asarray(suspension_shear_pa)
    if suspension_shear_pa is not None and (
        turbulent.shape != tau.shape or not np.all(np.isfinite(turbulent) & (turbulent >= 0))
    ):
        raise ValueError("Suspension shear must be finite, nonnegative and aligned")
    shear_velocity = np.sqrt(turbulent / RHO)
    rouse = w / (0.4 * np.maximum(shear_velocity, 1e-12))
    ratio = tau / critical_shear(d, density, nu=nu)
    stage = np.maximum(ratio - 1, 0)
    # van Rijn saltation velocity, bounded to account for very high transport stages.
    saltation = 1.5 * np.sqrt((density / RHO - 1) * G * d) * stage**0.6
    suspended = rouse <= 2.5
    speed = np.where(suspended, u / (1 + 0.1 * rouse), np.minimum(0.75 * u, saltation))
    mobile = (stage > 0) & (u > 0) & (depth > 0)
    mode = np.where(suspended, State.SUSPENDED, State.BEDLOAD)
    # Phenomenological exchange rates, 1/s. Total boundary shear proxies grain shear.
    exposure = 1 + 4 * trap
    contact = np.minimum(rouse / 2.5, 1.0)
    stop = 0.012 * exposure * contact / np.sqrt(1 + stage)
    restart = restart_rate(ratio) / exposure
    uncover = 0.002 * np.clip(ratio - 4.0, 0.0, 10.0) / exposure
    return Rates(
        mode,
        np.where(mobile, speed, 0.0),
        stop,
        np.where(mobile, restart, 0.0),
        np.where(mobile, uncover, 0.0),
    )
