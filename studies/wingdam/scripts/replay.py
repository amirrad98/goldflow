"""Drive the unmodified GoldFlow particle engine with daily means, keeping record gaps."""

from __future__ import annotations

import argparse
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from check_runs import CFG, OUT, build
from lidar import DERIVED

from goldflow.core.models import State
from goldflow.hydrology import solve
from goldflow.particles import critical_shear, simulate

DAY = 86400


def seasonal_replay(per_day=100, substeps=1):
    """One independent pulse train per uninterrupted historical observation period."""
    obs = pd.read_csv(DERIVED / "daily.csv", parse_dates=["date"])
    net = build()
    groups = obs.date.diff().ne(pd.Timedelta(days=1)).cumsum()

    @lru_cache(maxsize=512)
    def field(q):
        return solve(net, q)

    tables = []
    classes = []
    for number, rows in obs.groupby(groups):
        n = len(rows)
        count = n * per_day
        discharges = rows.q_m3_s.to_numpy()
        # Count and averaging times are experimental. Total mass = 1 hypothetical kg per period.
        particles = CFG.particles.model_copy(
            update={
                "release_window_s": n * DAY,
                "count": count,
                "representative_mass_kg": 1 / count,
            }
        )
        settings = CFG.simulation.model_copy(
            update={
                "timestep_seconds": DAY / substeps,
                "duration_seconds": n * DAY,
                "frames": n + 1,
            }
        )

        def daily_field(t, discharges=discharges):
            return field(discharges[int(t // DAY)])

        seed = CFG.project.random_seed + int(number) - 1
        result = simulate(net, daily_field, particles, settings, seed)
        np.testing.assert_array_equal(result.times_s, np.arange(n + 1) * DAY)
        assert abs(result.diagnostics["mass_error_kg"]) < 1e-12
        states = result.states[1:]
        xy = result.xy[1:]
        moved = np.any(xy != net.start[0], axis=2)
        resting = np.isin(states, [State.DEPOSITED, State.TRAPPED])
        table = rows.copy()
        table["seed"] = seed
        table["pool_size"] = count
        table["released"] = (states != State.UNRELEASED).sum(axis=1)
        table["never_moved"] = (~moved & resting).sum(axis=1)
        table["rest_after_motion"] = (moved & resting).sum(axis=1)
        table["in_motion"] = np.isin(states, [State.SUSPENDED, State.BEDLOAD]).sum(axis=1)
        table["exited"] = (states == State.EXITED).sum(axis=1)
        table["new_exits"] = np.diff(np.r_[0, table.exited.to_numpy()])
        table["inlet_shear_pa"] = [field(q).shear_pa[0] for q in discharges]
        table["minimum_shear_pa"] = [np.min(field(q).shear_pa) for q in discharges]
        for name in ["released", "exited"]:
            assert table[name].is_monotonic_increasing
        np.testing.assert_array_equal(
            table.released,
            table[["never_moved", "rest_after_motion", "in_motion", "exited"]].sum(axis=1),
        )
        assert table.released.iloc[-1] == count
        tables.append(table)
        print(rows.date.min().date(), n, table.iloc[-1, 6:11].to_dict(), flush=True)
        for mm in particles.diameters_mm:
            i = result.particles.diameter_m == mm * 0.001
            assert i.sum() == count // len(particles.diameters_mm)
            classes.append(
                {
                    "first_day": rows.date.min(),
                    "last_day": rows.date.max(),
                    "mm": mm,
                    "seed": seed,
                    "tau_critical_pa": critical_shear(mm * 0.001, particles.density_kg_m3),
                    "parcels": i.sum(),
                    "mean_m": result.particles.distance_m[i].mean(),
                    "never_moved": (result.particles.distance_m[i] == 0).mean(),
                    "rest_after_motion": (moved[-1, i] & resting[-1, i]).mean(),
                    "in_motion": np.isin(states[-1, i], [State.BEDLOAD, State.SUSPENDED]).mean(),
                    "exited": (states[-1, i] == State.EXITED).mean(),
                }
            )
    return pd.concat(tables), pd.DataFrame(classes)


if __name__ == "__main__":
    args = argparse.ArgumentParser()
    args.add_argument("--output", type=Path, default=OUT)
    output = args.parse_args().output
    flows, grains = seasonal_replay()
    flows.to_csv(output / "daily_replay.csv", index=False)
    grains.to_csv(output / "daily_replay_sizes.csv", index=False)
    # Independent realizations caused by splitting waiting times at noon instead of just midnight.
    shorter, _ = seasonal_replay(substeps=2)
    np.testing.assert_array_equal(flows.released, shorter.released)
    check = shorter[["date", "pool_size", "released", "exited"]].copy()
    check["baseline_exited"] = flows.exited
    check["absolute_fraction_change"] = (
        check.exited - check.baseline_exited
    ).abs() / check.pool_size
    check.to_csv(output / "daily_replay_timestep.csv", index=False)
    print("Largest change as fraction of window mass", check.absolute_fraction_change.max())
