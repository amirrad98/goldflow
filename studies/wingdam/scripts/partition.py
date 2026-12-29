"""Stress partition experiment. See the section on form resistance in CYCLES.md."""

import numpy as np
import pandas as pd
from floods import OUT, ROOT, by_zone

from goldflow.cycles import hydraulics, load_experiment, replay
from goldflow.particles import settling_velocity
from goldflow.particles.physics import point_rates


def test_fields(exp, flows, divisor):
    """Change skin stress, holding turbulence for suspension and host scour fixed."""
    p = exp.base.particles
    d = np.asarray(p.diameters_mm) * 0.001
    w = settling_velocity(d, p.density_kg_m3, p.shape_factor)
    if p.settling_m_s is not None:
        w.fill(p.settling_m_s)
    n_grain = np.asarray(exp.bed.host_d50_m) ** (1 / 6) / divisor
    f = np.minimum(1, (n_grain / exp.network.manning_n) ** 2)
    return f, [
        point_rates(
            h.depth_m,
            h.velocity_m_s,
            h.shear_pa * f,
            d,
            p.density_kg_m3,
            w,
            suspension_shear_pa=h.shear_pa,
        )
        for h in flows
    ]


def main():
    exp = load_experiment(ROOT / "cycles.yaml")
    if exp.bed.pockets:
        raise ValueError("Re-evaluate the slot escape term before partitioning its stress")
    flows = hydraulics(exp)
    scores = []
    checks = []
    profiles = pd.DataFrame(
        {"reach": np.arange(len(exp.network.start)), "host_d50_m": exp.bed.host_d50_m}
    )
    for name, divisor in (("strickler", 25.6), ("li_liu", 20.0)):
        fraction, fields = test_fields(exp, flows, divisor)
        profiles[name + "_share"] = fraction
        start = exp.base.project.random_seed
        for seed in range(start, start + 16):
            run = replay(exp, flows=flows, seed=seed, rate_tables=fields)
            t = run.trace
            table = run.daily()
            z = by_zone(run).assign(scenario=name, seed=seed)
            scores.append(z)
            coarse = t.particles.diameter_m == 0.003
            row = {
                "scenario": name,
                "seed": seed,
                "anchor_n": int(table.rest_n.iloc[1]),
                "r41_surface_3mm_first_crest": int(
                    ((t.reach[2] == 41) & (t.states[2] == 3) & coarse).sum()
                ),
                "past_r41_3mm_d3": int(((t.reach[2] > 41) & coarse).sum()),
                "max_mass_error_kg": table.mass_error_kg.abs().max(),
            }
            for d in (28, 35, 105):
                for k in ("never_moved", "rest", "persistent", "exited", "moving"):
                    row[f"{k}_d{d}_n"] = int(table[f"{k}_n"].iloc[d - 1])
                if row[f"persistent_d{d}_n"] != z[f"same_d{d}_n"].sum():
                    raise ArithmeticError("Unbalanced zones")
            checks.append(row)
    profiles.to_csv(OUT / "stress_shares.csv", index=False)
    trials = pd.DataFrame(checks)
    trials.to_csv(OUT / "stress_trials.csv", index=False)
    pd.concat(scores).to_csv(OUT / "stress_zones.csv", index=False)
    print(
        trials.groupby("scenario")[
            ["anchor_n", "persistent_d35_n", "persistent_d105_n", "never_moved_d105_n"]
        ]
        .mean()
        .to_string()
    )


if __name__ == "__main__":
    main()
