"""Hold release conditions fixed for 48 h, then carry the grains through three full cycles.

This is a sensitivity experiment with a labelled conditioning phase. It makes no
claim that the 1987 measurements lasted two days or preceded a 1939 event.
"""

import argparse
from dataclasses import replace

import numpy as np
import pandas as pd
from paired import HERE, OUT, SEEDS, ZONES, scenario
from scripts.floods import bins
from visit import PAIRS, SURFACES, TARGET

from goldflow.cycles import DAY, Replay, renewal_steps, window_stress
from goldflow.hydrology.streamlines import Triangles
from goldflow.hydrology.unstructured import import_fields
from goldflow.mesh_cycles import read_cells
from goldflow.particles.mesh import prepare_step, track

WINDOWS = ("control", "site2", "site3")
TIMES = (2, 37, 72, 107)


def observations():
    t = pd.read_csv(HERE / "temperature/june1987.csv")
    for k, (q, c) in PAIRS.items():
        d = t[t.site == k].iloc[0]
        assert d.q_m3_s == q and d.temperature_c == c and d.date == "1987-06-16"
        np.testing.assert_allclose(d.nu_m2_s, d.mu_Pa_s / d.rho_kg_m3, rtol=1e-12)
    return t


def forcing(a, which):
    """Record exact source dates and model time independently, including the reference control."""
    daily = a.days.copy()
    daily["nu_m2_s"] = a.base.particles.kinematic_viscosity_m2_s
    if which == "control":
        first = daily.iloc[:2].copy()
    else:
        site = int(which[-1])
        d = observations().set_index("site").loc[site]
        first = pd.DataFrame(
            [
                {
                    "date": pd.to_datetime(d.date),
                    "station": "Godin site " + str(site),
                    "q_m3_s": d.q_m3_s,
                    "flag": "field spot",
                    "nu_m2_s": d.nu_m2_s,
                }
            ]
            * 2
        )
    records = [first.assign(stage="release")] + [
        daily.assign(stage=f"cycle {i}") for i in (1, 2, 3)
    ]
    log = pd.concat(records, ignore_index=True)
    log.insert(0, "experiment_day", np.arange(1, 108))
    log.insert(1, "start", which)
    assert len(log) == 107
    np.testing.assert_array_equal(log.q_m3_s.to_numpy()[2:], np.tile(daily.q_m3_s, 3))
    return log


def calculate(surface, selected):
    case = "combined" if surface == "area" else "relief"
    exp, path = scenario(case)
    assert exp.anchor == 1 and exp.config.release_window_s == 2 * DAY
    m = read_cells(exp, path)
    flows = import_fields(exp.config.hydraulic_file, exp.network)
    mesh = Triangles(m["xy"], m["cells"], m["s"] < 0, m["s"] >= m["length"])
    params = exp.base.particles.model_copy(update={"release_window_s": 2 * DAY})
    steps = {}

    def add(data, nu):
        for j, q in enumerate(data["q"]):
            if q in steps:
                raise ValueError("Ambiguous field")
            steps[q] = prepare_step(
                mesh,
                *[data[k][j] for k in ("active", "h", "hu", "hv", "tau")],
                q,
                params.model_copy(update={"kinematic_viscosity_m2_s": nu[q]}),
                linear_stress=True,
            )

    add(m, dict.fromkeys(m["q"], params.kinematic_viscosity_m2_s))
    if selected != ["control"]:
        cfg = exp.config.model_copy(update={"hydraulic_file": TARGET / (surface + ".csv")})
        obs = observations()
        checks = replace(exp, config=cfg, days=obs)
        v = read_cells(checks, TARGET / f"{surface}_cells.npz")
        for col in ("xy", "cells", "origin", "s", "r", "length"):
            np.testing.assert_array_equal(m[col], v[col])
        with np.load(path) as f, np.load(TARGET / f"{surface}_cells.npz") as h:
            np.testing.assert_allclose(f["z"], h["z"], rtol=0, atol=1e-9)
        add(v, obs.set_index("q_m3_s").nu_m2_s.to_dict())
        flows.update(import_fields(cfg.hydraulic_file, exp.network))

    renew = tuple(2 + i for i in renewal_steps(exp))
    assert renew == (38, 73)
    for which in selected:
        folder = TARGET / surface / which
        folder.mkdir(parents=True, exist_ok=True)
        events = forcing(exp, which)
        events["renew"] = events.experiment_day.isin([x + 1 for x in renew])
        sequence = [steps[q] for q in events.q_m3_s]
        np.testing.assert_array_equal([s.nu for s in sequence], events.nu_m2_s)
        hydro = [flows[q] for q in events.q_m3_s]
        shear = window_stress(
            exp.network, np.array([f.shear_pa for f in hydro]), exp.config.scour_span_m
        )
        events.rename(columns={"date": "source_date"}).to_csv(folder / "schedule.csv", index=False)
        pd.DataFrame([steps[q].direction.diagnostics for q in np.unique(events.q_m3_s)]).to_csv(
            folder / "flux.csv", index=False
        )
        group = []
        ledgers = []
        control = pd.read_csv(OUT / "runs" / case / "linear/zones_by_seed.csv")
        for j in range(SEEDS):
            seed = exp.base.project.random_seed + j
            planar = track(
                mesh,
                m["origin"],
                m["r"],
                exp.network,
                sequence,
                [DAY] * len(sequence),
                params,
                exp.bed,
                seed,
                scour_shear_pa=shear,
                refresh_steps=renew,
                mesh_crs=exp.crs,
            )
            t = planar.trace
            replay = Replay(replace(exp, days=events), hydro, shear, t)
            log = (
                replay.daily().drop(columns=["block", "experiment_day", "start"]).assign(seed=seed)
            )
            log = log.rename(columns={"forcing_date": "source_date"})
            assert not log.rock_n.any() and log.mass_error_kg.abs().max() < 1e-11
            byzone = pd.DataFrame({"seed": seed, "zone": np.arange(1, 21)})
            zone = bins(exp, t, 1)
            for day in TIMES:
                held = t.persisted(1, day - 1)
                np.testing.assert_array_equal(planar.xy[1, held], planar.xy[day - 1, held])
                byzone[f"d{day}"] = np.bincount(zone[held], minlength=20)
                assert held.sum() == log.persistent_n.iloc[day - 1]
            if which == "control":
                np.testing.assert_array_equal(
                    control.loc[control.seed == seed, "anchor_n"], byzone.d2
                )
            if j == 0:
                with np.load(OUT / "runs" / case / "linear/trajectories.npz") as baseline:
                    for key, x in [
                        ("release_s", t.release_s),
                        ("diameter_m", t.particles.diameter_m),
                    ]:
                        np.testing.assert_array_equal(baseline[key], x)
                    if which == "control":
                        for key in ["states", "cover_m", "remobilizations", "distance_m"]:
                            np.testing.assert_array_equal(baseline[key][:2], getattr(t, key)[:2])
                np.savez_compressed(
                    folder / "sample.npz",
                    states=t.states,
                    diameter_m=t.particles.diameter_m,
                    release_s=t.release_s,
                    mass_kg=t.particles.mass_kg,
                    xy=planar.xy,
                    cover_m=t.cover_m,
                    remobilizations=t.remobilizations,
                    distance_m=t.distance_m,
                )
            ledgers.append(log)
            group.append(byzone)
            if j % 4 == 0 or j == SEEDS - 1:
                print(surface, which, seed, held.sum(), flush=True)
        pd.concat(ledgers, ignore_index=True).to_csv(folder / "ledger.csv", index=False)
        pd.concat(group, ignore_index=True).to_csv(folder / "zones.csv", index=False)


def summary():
    tables = []
    for surface in SURFACES:
        for which in WINDOWS:
            folder = TARGET / surface / which
            z = pd.read_csv(folder / "zones.csv")
            log = pd.read_csv(folder / "ledger.csv")
            assert len(z) == SEEDS * 20 and len(log) == SEEDS * 107
            np.testing.assert_array_equal(z.zone, np.tile(np.arange(1, 21), SEEDS))
            np.testing.assert_array_equal(z.seed, np.repeat(42026 + np.arange(SEEDS), 20))
            np.testing.assert_array_equal(log.seed, np.repeat(42026 + np.arange(SEEDS), 107))
            np.testing.assert_array_equal(log.day, np.tile(np.arange(1, 108), SEEDS))
            assert log.mass_error_kg.abs().max() < 1e-11 and not log.rock_n.any()
            assert log.groupby("seed").persistent_n.diff().dropna().le(0).all()
            for day in TIMES:
                np.testing.assert_array_equal(
                    z.groupby("seed")[f"d{day}"].sum(), log.loc[log.day == day, "persistent_n"]
                )
            values = z.groupby("zone")[[f"d{d}" for d in TIMES]].mean()
            assert (np.diff(values, axis=1) <= 0).all()
            values["survival_pct"] = 100 * values.d107 / values.d2.replace(0, np.nan)
            values["rank"] = values.d107.rank(ascending=False, method="min").where(values.d107 > 0)
            values["max_mass_error_kg"] = log.mass_error_kg.abs().max()
            tables.append(values.reset_index().assign(surface=surface, start=which))
    full = pd.concat(tables, ignore_index=True)
    full.to_csv(TARGET / "arrival.csv", index=False, float_format="%.12g")
    print(full[full.zone.isin(ZONES)].round(2).to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["simulate", "summary"])
    p.add_argument("--surface", choices=SURFACES)
    p.add_argument("--start", nargs="+", choices=WINDOWS, default=list(WINDOWS))
    a = p.parse_args()
    if a.mode == "summary":
        summary()
    else:
        for s in [a.surface] if a.surface else SURFACES:
            calculate(s, a.start)
