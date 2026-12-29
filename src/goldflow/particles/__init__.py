"""Downstream transport of representative parcels with stochastic bed exchange."""

import math
from collections.abc import Callable

import numpy as np

from goldflow.core.config import ParticleConfig, SimulationConfig
from goldflow.core.models import DrainageNetwork, HydraulicField, Particle, SimulationResult, State
from goldflow.hydrology import validate_network

from .physics import Rates, critical_shear, rates, settling_velocity

__all__ = ["critical_shear", "settling_velocity", "simulate"]


def _release(network, config, rng):
    n = config.count
    sources = network.sources if config.source_reaches is None else np.array(config.source_reaches)
    if np.any(sources >= len(network.start)) or np.any(
        config.initial_offset_m >= network.length_m[sources]
    ):
        raise ValueError("Source reach and initial offset must lie inside the network")
    source = rng.choice(sources, n)
    sizes = np.array(config.diameters_mm) * 0.001
    # Balanced classes, randomly permuted so source assignment is independent of size.
    grain = rng.permutation(np.arange(n) % len(sizes))
    diameter = sizes[grain]
    w = settling_velocity(
        sizes, config.density_kg_m3, config.shape_factor, nu=config.kinematic_viscosity_m2_s
    )
    if config.settling_m_s is not None:
        w.fill(config.settling_m_s)
    mass = config.representative_mass_kg
    p = Particle(
        reach=source.copy(),
        offset_m=np.full(n, config.initial_offset_m, dtype=float),
        mass_kg=np.full(n, mass, dtype=float)
        if mass is not None
        else config.density_kg_m3 * np.pi * diameter**3 / 6,
        density_kg_m3=np.full(n, config.density_kg_m3),
        diameter_m=diameter,
        shape_factor=np.full(n, config.shape_factor),
        settling_m_s=w[grain],
        state=np.full(n, State.UNRELEASED, dtype=np.int8),
        source=source,
        distance_m=np.zeros(n),
        motion_s=np.zeros(n),
        depositions=np.zeros(n, dtype=int),
        remobilizations=np.zeros(n, dtype=int),
    )
    return p, grain, sizes, w, rng.uniform(0, config.release_window_s, n)


def _wait(rate, rng):
    """Independent exponential waiting times with infinite wait for zero rate."""
    return np.divide(
        rng.exponential(size=len(rate)), rate, out=np.full(len(rate), np.inf), where=rate > 0
    )


def _advance(
    p: Particle,
    grain,
    network,
    lengths,
    table: Rates,
    sim,
    remaining,
    rng,
    stops,
    starts,
    storage=None,
    navigation=None,
):
    """Consume remaining time at every event, reach junction or triangular-mesh face."""
    active = np.flatnonzero((remaining > 0) & (p.state != State.EXITED))
    linear = navigation.linear if navigation is not None else None
    while active.size:
        resting = p.state[active] >= State.DEPOSITED
        if sim.remobilization and resting.any():
            i = active[resting]
            key = grain[i], p.reach[i]
            exposed = (
                table.restart[key]
                if linear is None
                else linear.restart(navigation.pos[i], p.reach[i], grain[i])
            )
            rate = (
                storage.restart(i, exposed)
                if storage is not None
                else np.where(p.state[i] == State.TRAPPED, table.uncover[key], exposed)
            )
            if navigation is not None:
                navigation.limit_restart(i, p.reach[i], grain[i], rate, table.speed)
            remaining[i] -= _wait(rate, rng)
            resumed = i[remaining[i] > 0]
            if storage is not None:
                storage.leave(resumed)
            p.remobilizations[resumed] += 1
            np.add.at(starts, p.reach[resumed], 1)
            active = active[remaining[active] > 0]
        elif not sim.remobilization:
            active = active[~resting]
        if not active.size:
            return

        i = active
        reach = p.reach[i]
        key = grain[i], reach
        if navigation is None:
            gap = np.maximum(lengths[reach] - p.offset_m[i], 0.0)
            destination = network.downstream[reach]
        else:
            gap, destination = navigation.path(i, reach)
        if linear is None:
            speed, mode, stop = table.speed[key], table.mode[key], table.stop[key]
        else:
            local, limit = linear.segment(navigation.pos[i], reach, grain[i], gap)
            speed, mode, stop = local.speed, local.mode, local.stop * storage.bed.contact_factor
        p.state[i] = np.where(speed > 0, mode, State.BEDLOAD)
        crossing = np.divide(gap, speed, out=np.full(len(i), np.inf), where=speed > 0)
        wait = np.full(len(i), np.inf)
        if sim.deposition:
            wait = np.where(speed > 0, _wait(stop, rng), 0.0)
            if linear is not None:
                # An internal threshold encounter is a landing, never a face transfer.
                arrest = np.divide(limit, speed, out=np.full(len(i), np.inf), where=speed > 0)
                wait = np.minimum(wait, arrest)
                crossing[np.isfinite(limit)] = np.inf
        dt = np.minimum(np.minimum(crossing, wait), remaining[i])
        step = np.minimum(speed * dt, gap)
        if navigation is not None:
            navigation.move(i, reach, step, remaining[i], dt, p.state[i])
        p.offset_m[i] += step
        p.distance_m[i] += step
        p.motion_s[i] += np.where(speed > 0, dt, 0.0)
        remaining[i] -= dt

        landed = i[wait == dt]
        if landed.size:
            r = p.reach[landed]
            if storage is None:
                trapped = rng.random(len(r)) < network.trap[r]
                p.state[landed] = np.where(trapped, State.TRAPPED, State.DEPOSITED)
            else:
                storage.land(landed)
            p.depositions[landed] += 1
            np.add.at(stops, r, 1)

        crossed = i[crossing == dt]
        if crossed.size:
            nxt = destination[crossing == dt]
            exited = crossed[nxt < 0]
            if navigation is None:
                p.offset_m[exited] = lengths[p.reach[exited]]
            p.state[exited] = State.EXITED
            remaining[exited] = 0.0
            inside = crossed[nxt >= 0]
            p.reach[inside] = nxt[nxt >= 0]
            p.offset_m[inside] = 0.0
        active = i[remaining[i] > 0]


def simulate(
    network: DrainageNetwork,
    field: HydraulicField | Callable[[float], HydraulicField],
    particles: ParticleConfig,
    simulation: SimulationConfig,
    seed: int,
) -> SimulationResult:
    """Sample a steady field or a time-dependent field evaluated at step starts."""
    validate_network(network)
    rng = np.random.default_rng(seed)
    p, grain, sizes, w, release_s = _release(network, particles, rng)
    initial = float(p.mass_kg.sum())
    lengths = network.length_m
    unit = (network.end - network.start) / lengths[:, None]
    stops = np.zeros(len(lengths), dtype=int)
    starts = np.zeros_like(stops)
    dt, total = simulation.timestep_seconds, simulation.duration_seconds
    steps = math.ceil(total / dt)
    if (steps - 1) * dt >= total:  # guard floating-point overshoot in division
        steps -= 1
    samples = np.linspace(0, steps, min(steps + 1, simulation.frames), dtype=int)
    times = np.minimum(samples * dt, total)
    times[-1] = total
    xy = np.empty((len(samples), particles.count, 2))
    states = np.empty(xy.shape[:2], dtype=np.int8)
    frame = 0
    table = None
    for k in range(steps + 1):
        if k == samples[frame]:
            xy[frame] = network.start[p.reach] + unit[p.reach] * p.offset_m[:, None]
            states[frame] = p.state
            frame += 1
        if k == steps:
            break
        t = k * dt
        end = total if k == steps - 1 else (k + 1) * dt
        if table is None or callable(field):
            current = field(t) if callable(field) else field
            table = rates(
                network,
                current,
                sizes,
                particles.density_kg_m3,
                w,
                nu=particles.kinematic_viscosity_m2_s,
            )
        remaining = end - np.maximum(release_s, t)
        _advance(p, grain, network, lengths, table, simulation, remaining, rng, stops, starts)

    mass = np.array([p.mass_kg[p.state == state].sum() for state in State])
    deposited = float(mass[State.DEPOSITED] + mass[State.TRAPPED])
    exited = float(mass[State.EXITED])
    diagnostics = {
        "initial_mass_kg": initial,
        "unreleased_mass_kg": float(mass[State.UNRELEASED]),
        "mobile_mass_kg": float(mass[State.SUSPENDED] + mass[State.BEDLOAD]),
        "deposited_mass_kg": deposited,
        "exited_mass_kg": exited,
        "mass_error_kg": float(initial - mass.sum()),
    }
    return SimulationResult(p, times, xy, states, deposited, exited, diagnostics, stops, starts)
