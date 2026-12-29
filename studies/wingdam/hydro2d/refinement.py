"""Discretization checks using discharges solved on three grids and two bed assumptions."""

import argparse
from dataclasses import replace

import numpy as np
import pandas as pd

from goldflow.core.models import State
from goldflow.cycles import load_experiment, replay
from goldflow.particles import critical_shear

if __package__:
    from .coupling import FINE, OUT, ROOT
    from .routes import trajectories
else:
    from coupling import FINE, OUT, ROOT
    from routes import trajectories

LIB = {"main": "fields.csv", "cut": "cut.csv", "coarse": "coarse.csv", "fine": "fine.csv"}


def metrics(run, model, case, seed):
    t = run.trace
    p = t.particles.diameter_m == 0.003
    day = run.daily().iloc[-1]
    return {
        "case": case,
        "routing": model,
        "seed": seed,
        "anchor_n": t.resting(1).sum(),
        "persistent_d3_n": day.persistent_n,
        "never_moved_d3_n": day.never_moved_n,
        "rest_d3_n": day.rest_n,
        "exited_d3_n": day.exited_n,
        "mass_error_kg": day.mass_error_kg,
        "surface_r41_3mm": (p & (t.reach[2] == 41) & (t.states[2] == State.DEPOSITED)).sum(),
        "past_r41_3mm": (p & (t.reach[2] > 41)).sum(),
        "exited_3mm": (p & (t.states[2] == State.EXITED)).sum(),
    }


def run_case(name, seeds):
    folder = OUT / "flow/refinement"
    folder.mkdir(exist_ok=True, parents=True)
    e = load_experiment(ROOT / "cycles.yaml")
    cfg = e.config.model_copy(
        update={
            "blocks": 1,
            "end_date": e.days.date.iloc[2].date(),
            "hydraulic_file": ROOT / "hydro2d" / LIB[name],
        }
    )
    e = replace(e, days=e.days.iloc[:3], config=cfg)
    path = OUT / "flow" / ("cells.npz" if name == "main" else f"{name}_cells.npz")
    results = []
    for seed, _, r in trajectories(e, path, folder / name, seeds, subset=True):
        results.append(metrics(r, "2D paths", name, seed))
        reduced = replay(e, seed=seed)
        results.append(metrics(reduced, "reach", name, seed))
        if not np.array_equal(reduced.trace.release_s, r.trace.release_s):
            raise ValueError("Require paired release clocks")
    tab = pd.DataFrame(results)
    tab.to_csv(folder / f"{name}.csv", index=False)
    print(
        name,
        tab.groupby("routing")[["surface_r41_3mm", "past_r41_3mm", "persistent_d3_n"]].mean(),
        flush=True,
    )


def compare():
    folder = OUT / "flow"

    def data(case, q):
        df = pd.read_csv(ROOT / "hydro2d" / LIB[case])
        return df.loc[df.discharge_m3_s == q].sort_values("reach").shear_pa.to_numpy()

    threshold = critical_shear(0.003, 19320)
    summary = []
    for q in FINE:
        base = data("main", q)
        for case in LIB:
            alternative = data(case, q)
            audit = pd.read_csv(folder / f"{case}_audit.csv")
            row = audit.loc[audit.q_m3_s == q].iloc[0]
            summary.append(
                {
                    "q_m3_s": q,
                    "case": case,
                    "triangles": row.triangles,
                    "median_pa": np.median(alternative),
                    "median_abs_change_pa": np.median(abs(base - alternative)),
                    "p90_abs_change_pa": np.quantile(abs(base - alternative), 0.9),
                    "reach_class_changed_3mm": (
                        (base > threshold) != (alternative > threshold)
                    ).sum(),
                    "r41_pa": row.r41_mean_pa,
                    "r41_fraction_above": row.r41_fraction_above,
                    "r41_connected": row.r41_connected_above,
                }
            )
    pd.DataFrame(summary).to_csv(folder / "mesh_comparison.csv", index=False)
    panel = pd.concat(pd.read_csv(folder / f"refinement/{name}.csv") for name in LIB)
    panel.to_csv(folder / "first_crest.csv", index=False)
    panel.groupby(["case", "routing"]).agg(
        seeds=("seed", "nunique"),
        r41_surface_mean=("surface_r41_3mm", "mean"),
        r41_surface_min=("surface_r41_3mm", "min"),
        r41_surface_max=("surface_r41_3mm", "max"),
        past_r41_mean=("past_r41_3mm", "mean"),
        past_r41_min=("past_r41_3mm", "min"),
        past_r41_max=("past_r41_3mm", "max"),
        mean_stayed=("persistent_d3_n", "mean"),
    ).to_csv(folder / "first_crest_summary.csv")
    # Distinguish the reach-binning sensitivity from a physical change to the flow.
    with np.load(folder / "cells.npz") as src:
        k = np.flatnonzero(src["q"] == 21.3)[0]
        m = np.column_stack([src["hu"][k], src["hv"][k]])
        w = src["areas"] * np.maximum(m @ src["unit"][41], 0) * src["active"][k]
        s = src["s"]
        edge = load_experiment(ROOT / "cycles.yaml").stations[41:43]
        start = np.isclose(s, edge[0], atol=1e-6, rtol=0)
        end = np.isclose(s, edge[1], atol=1e-6, rtol=0)
        middle = (s > edge[0]) & (s < edge[1]) & ~start & ~end
        cases = []
        for share in (1.0, 0.5, 0.0):
            weight = w * (middle + share * start + (1 - share) * end)
            stress = np.average(src["tau"][k], weights=weight)
            cases.append(
                {
                    "downstream_share": share,
                    "r41_mean_pa": stress,
                    "above_3mm_threshold": stress > threshold,
                }
            )
    pd.DataFrame(cases).to_csv(folder / "bend_bins.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--cases", nargs="+", choices=tuple(LIB), default=list(LIB))
    parser.add_argument("--seeds", type=int, default=16)
    args = parser.parse_args()
    for name in args.cases:
        run_case(name, args.seeds)
    if all((OUT / f"flow/refinement/{name}.csv").is_file() for name in LIB):
        compare()
