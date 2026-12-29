"""Count deposition events separately from material remaining on the bed."""

from collections.abc import Callable
from typing import Protocol

import numpy as np
import pandas as pd

from goldflow.core.config import Config
from goldflow.core.models import AccumulationMap, DrainageNetwork, SimulationResult, State


class SourceEstimator(Protocol):
    def estimate(
        self, observations: pd.DataFrame, forward: Callable[[Config], AccumulationMap]
    ) -> pd.DataFrame:
        """Return candidate source weights from independent observations."""
        ...


def accumulate(net: DrainageNetwork, sim: SimulationResult, crs: str) -> AccumulationMap:
    p = sim.particles
    rest = np.isin(p.state, [State.DEPOSITED, State.TRAPPED])
    xy = (net.start + net.end) / 2
    n = len(xy)
    mass = np.bincount(p.reach[rest], weights=p.mass_kg[rest], minlength=n)
    if not np.isclose(mass.sum(), sim.deposited_mass_kg, rtol=1e-10, atol=1e-16):
        raise ArithmeticError("Reach totals disagree with final resting mass")
    return AccumulationMap(
        pd.DataFrame(
            {
                "reach": np.arange(n),
                "x": xy[:, 0],
                "y": xy[:, 1],
                "mass_kg": mass,
                "relative": mass / mass.sum() if mass.sum() else np.zeros(n),
                "kg_per_m": mass / net.length_m,
                "count": np.bincount(p.reach[rest], minlength=n),
                "depositions": sim.deposition_counts,
                "remobilizations": sim.remobilization_counts,
            }
        ),
        crs,
    )


def summarize(sim: SimulationResult, mask=None) -> dict:
    p = sim.particles
    if mask is None:
        mask = np.ones(len(p.state), bool)
    m = p.mass_kg[mask]
    state = p.state[mask]
    d = p.distance_m[mask]
    mass = {s.name.lower() + "_kg": float(m[state == s].sum()) for s in State}
    total = m.sum()
    error = float(total - sum(mass.values()))
    if (
        not np.isfinite(total)
        or total <= 0
        or abs(error) > 1e-10 * total
        or not np.all(np.isfinite(d))
    ):
        raise ArithmeticError("Invalid parcel mass, distance or state budget")
    if mask.all() and (
        not np.isclose(total, sim.diagnostics["initial_mass_kg"], rtol=1e-10, atol=0)
        or abs(sim.diagnostics["mass_error_kg"]) > total * 1e-10
    ):
        raise ArithmeticError("Final mass differs from source mass")
    released = m[state != State.UNRELEASED].sum()
    return dict(
        released_kg=released,
        deposit_events_per_s=p.depositions[mask].sum() / sim.times_s[-1],
        remobilization_events_per_s=p.remobilizations[mask].sum() / sim.times_s[-1],
        count=len(d),
        initial_kg=float(total),
        **mass,
        resting_kg=mass["deposited_kg"] + mass["trapped_kg"],
        retention_fraction=1 - mass["exited_kg"] / total,
        mean_distance_m=d.mean(),
        p10_m=np.quantile(d, 0.1),
        median_m=np.median(d),
        p90_m=np.quantile(d, 0.9),
        depositions=p.depositions[mask].sum(),
        remobilizations=p.remobilizations[mask].sum(),
        mass_error_kg=error,
    )


def sizes(sim: SimulationResult) -> pd.DataFrame:
    diameter = sim.particles.diameter_m
    return pd.DataFrame(
        [dict(diameter_mm=1000 * d, **summarize(sim, diameter == d)) for d in np.unique(diameter)]
    )


def ensemble(cfg: Config, run_one: Callable[[float, float, int], SimulationResult]) -> pd.DataFrame:
    """Independent uniform perturbations around each scenario, reproducible between runs."""
    rng = np.random.default_rng(cfg.project.random_seed)
    rows = []
    a = cfg.analysis
    for scenario in cfg.hydrology.scenarios:
        for i in range(a.samples):
            dq, dn = rng.uniform(1 - a.relative_spread, 1 + a.relative_spread, 2)
            seed = int(rng.integers(2**32))
            q = cfg.hydrology.discharge_m3_s[scenario] * dq
            sim = run_one(q, dn, seed)
            rows.append(
                dict(
                    scenario=scenario,
                    sample=i,
                    seed=seed,
                    discharge_m3_s=q,
                    roughness_multiplier=cfg.hydrology.roughness_multiplier * dn,
                    **summarize(sim),
                )
            )
    return pd.DataFrame(rows)
