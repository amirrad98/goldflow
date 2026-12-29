"""Laboratory fall-speed sensitivity on the Wingdam reference flows. See GOLD.md."""

from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

from goldflow.core.models import State
from goldflow.cycles import Experiment, hydraulics, load_experiment, replay
from goldflow.particles import critical_shear, settling_velocity
from goldflow.particles.physics import rates

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT.parents[1] / "outputs/wingdam_cycles/settling.csv"
# Walsh & Rao (1988), MIRL 76, p. 27, Table 6. Natural gold only.
# Projected diameter in mm -> nominal Corey factor and clear-water speed in m/s.
GROUPS = {0.297: ((0.3, 0.089), (0.7, 0.179)), 1.41: ((0.1, 0.184), (0.7, 0.468))}


def compare(exp: Experiment) -> pd.DataFrame:
    """Run separate single-size cohorts so each override applies to exactly one class."""
    if exp.anchor != 1 or len(exp.days) != 35 or exp.config.blocks != 3:
        raise ValueError("This experiment requires day 2 as anchor and three 35-day blocks")
    flows = hydraulics(exp)
    p = exp.base.particles
    seeds = range(exp.base.project.random_seed, exp.base.project.random_seed + 16)
    rows = []
    for mm, measured in GROUPS.items():
        d = mm * 1e-3
        for corey, override in ((None, None), *measured):
            speed = override or float(settling_velocity(d, p.density_kg_m3, p.shape_factor))
            params = p.model_copy(
                update={"count": 1000, "diameters_mm": [mm], "settling_m_s": override}
            )
            trial = replace(exp, base=exp.base.model_copy(update={"particles": params}))
            # Length-time diagnostic of the available regime, independent of occupancy.
            suspended_length = 0.0
            for field in flows:
                table = rates(exp.network, field, np.array([d]), p.density_kg_m3, np.array([speed]))
                mask = (table.mode[0] == State.SUSPENDED) & (table.speed[0] > 0)
                suspended_length += exp.network.length_m[mask].sum()
            for seed in seeds:
                run = replay(trial, flows=flows, seed=seed)
                frame = run.daily()  # includes mass and event checks
                grains = run.trace.particles
                np.testing.assert_array_equal(grains.settling_m_s, speed)
                np.testing.assert_array_equal(grains.mass_kg, p.representative_mass_kg)
                row = {
                    "diameter_mm": mm,
                    "fall_law": "reference" if override is None else "MIRL76_table6",
                    "laboratory_corey": corey,
                    "settling_m_s": speed,
                    "critical_pa": float(critical_shear(d, p.density_kg_m3)),
                    "suspended_length_time_fraction": suspended_length
                    / (len(flows) * exp.stations[-1]),
                    "seed": seed,
                    "count": params.count,
                    "released_mass_kg": grains.mass_kg.sum(),
                    "max_mass_error_kg": frame.mass_error_kg.abs().max(),
                    "eligible_d2_n": int(frame.rest_n.iloc[exp.anchor]),
                }
                for day in (35, 70, 105):
                    for item in ("persistent", "rest", "exited"):
                        row[f"{item}_d{day}_n"] = int(frame[f"{item}_n"].iloc[day - 1])
                rows.append(row)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    experiment = load_experiment(ROOT / "cycles.yaml")
    if not experiment.config.hydraulic_file:
        raise ValueError("Reference ANUGA flows are required")
    result = compare(experiment)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(OUT, index=False)
    print(
        result.groupby(["diameter_mm", "fall_law", "settling_m_s"])[
            ["eligible_d2_n", "persistent_d35_n", "persistent_d105_n", "exited_d105_n"]
        ]
        .mean()
        .to_string()
    )
