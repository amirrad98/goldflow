"""Independent checks of delivered inputs, hydraulics, ledgers and mapped trajectories."""

import argparse
import hashlib
import json
from functools import lru_cache

import numpy as np
import pandas as pd
from numpy.testing import assert_allclose as close
from numpy.testing import assert_array_equal as equal
from paired import CASES, DAYS, OUT, PRIOR, SCENES, SEEDS, scenario
from results import SUMMARY, experiments
from scripts.check_paths import (
    check_flux,
    check_geometry,
    check_ledger,
    check_segments,
    check_tables,
)

from goldflow.hydrology.streamlines import Triangles
from goldflow.mesh_cycles import read_cells


@lru_cache(None)
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def original(tab, method):
    reference = {
        "reach": "zone_trials.csv",
        "cell": "paths/zone_trials.csv",
        "linear": "paths/linear/zone_trials.csv",
    }[method]
    old = pd.read_csv(PRIOR / reference)
    if method == "reach":
        old = old.loc[old.scenario == "anuga"]
    old = old.drop(columns="scenario", errors="ignore").sort_values(["seed", "zone"])
    assert len(old) == 320
    for col in old:
        a, b = tab[col].to_numpy(), old[col].to_numpy()
        if b.dtype.kind == "f":
            close(a, b, atol=1e-9, rtol=0, equal_nan=True)
        else:
            equal(a, b)


def trial(case, method):
    exp, path = scenario(case)
    folder = OUT / "runs" / case / method
    meta = json.loads((folder / "experiment.json").read_text())
    cfg = exp.config
    assert meta["method"] == method and meta["case"] == case
    assert meta["first_seed"] == 42026 and meta["seeds"] == SEEDS
    expected = {
        "profile": cfg.host_profile,
        "reach_fields": cfg.hydraulic_file,
        "daily": cfg.daily_file,
        "base": cfg.base_config,
        "mesh": path,
    }
    if cfg.viscosity_file:
        expected["viscosity"] = cfg.viscosity_file
        equal(meta["kinematic_viscosity_m2_s"], exp.days.nu_m2_s)
    else:
        equal(meta["kinematic_viscosity_m2_s"], exp.base.particles.kinematic_viscosity_m2_s)
    assert meta["input_hashes"] == {k: sha(f) for k, f in expected.items()}
    assert not exp.bed.pockets and exp.base.project.mode == "real"
    assert exp.base.particles.count == 5000 and exp.base.particles.representative_mass_kg == 0.0002
    t = pd.read_csv(folder / "ledger.csv")
    by = pd.read_csv(folder / "zones_by_seed.csv")
    sizes = pd.read_csv(folder / "sizes_by_zone.csv")
    ndays = len(exp.days) * cfg.blocks
    days = [x for x in DAYS if x <= ndays]
    assert ndays == days[-1] and ndays in (28, 105)
    equal(t.day, np.tile(np.arange(1, ndays + 1), SEEDS))
    equal(t.seed, np.repeat(42026 + np.arange(SEEDS), ndays))
    equal(by.seed, np.repeat(42026 + np.arange(SEEDS), 20))
    equal(by.zone, np.tile(np.arange(1, 21), SEEDS))
    equal(sizes.diameter_mm, np.tile([0.05, 0.1, 0.5, 1.0, 3.0], SEEDS * 20))
    equal(sizes.zone, np.repeat(by.zone, 5))
    equal(sizes.seed, np.repeat(by.seed, 5))
    if case == "original":
        original(by, method)
    assert (sizes.held <= sizes.eligible).all() and (sizes.held >= 0).all()
    assert sizes.groupby(["seed", "diameter_mm"]).eligible.sum().max() <= 1000
    equal(sizes.eligible.to_numpy().reshape(-1, 5).sum(axis=1), by.anchor_n)
    equal(sizes.held.to_numpy().reshape(-1, 5).sum(axis=1), by[f"same_d{ndays}_n"])
    assert (by.anchor_covered_n <= by.anchor_n).all()
    assert (by.held_covered_n <= by[f"same_d{ndays}_n"]).all()
    end = t[t.day == ndays]
    assert t.mass_error_kg.abs().max() < 1e-11
    assert (t.exited_n.to_numpy().reshape(SEEDS, ndays)[:, 1:] >= 0).all()
    assert t.groupby("seed").exited_n.diff().dropna().ge(0).all()
    assert t.groupby("seed").persistent_n.diff().dropna().le(0).all()
    assert t.persistent_n.isna().equals(t.day == 1)
    budget = t.rest_n + t.never_moved_n + t.moving_n + t.exited_n
    equal(budget[t.day >= 2], 5000)
    assert (budget[t.day == 1] <= 5000).all()
    assert (t.buried_n <= t.rest_n).all()
    equal((t.burials - t.exposures).groupby(t.seed).cumsum(), t.buried_n)
    if case == "closed":
        equal(t.entries, 0)
    prev = by.anchor_n
    for day in days:
        held = by.anchor_n if day == 2 else by[f"same_d{day}_n"]
        all_rest = by.anchor_n if day == 2 else by[f"rest_d{day}_n"]
        assert (held <= prev).all() and (held <= all_rest).all() and (held >= 0).all()
        equal(all_rest.groupby(by.seed).sum(), t[t.day == day].rest_n)
        equal(held.groupby(by.seed).sum(), t[t.day == day].persistent_n)
        prev = held
    if ndays == 105:
        assert (by.spring_held_n >= prev).all() and (by.spring_held_n <= by.rest_d35_n).all()
    if method != "reach":
        flow = pd.read_csv(folder / "flux_projection.csv")
        equal(flow.q_m3_s, np.unique(exp.days.q_m3_s))
        close(flow.inflow_m3_s, flow.q_m3_s)
        close(flow.outflow_m3_s, flow.q_m3_s)
        assert (flow.max_cell_residual_m3_s < 1e-8 * flow.q_m3_s).all()
    return {
        "case": case,
        "method": method,
        "days": ndays,
        "seeds": SEEDS,
        "rows": len(t),
        "max_residual_kg": t.mass_error_kg.abs().max(),
        "mean_exit": end.exited_n.mean(),
        "mean_continuous": end.persistent_n.mean(),
        "mean_stopped": end.rest_n.mean(),
    }


def full_track(case, method):
    exp, path = scenario(case)
    folder = OUT / "runs" / case / method
    grids = None
    if method != "reach":
        grids = read_cells(exp, path)
        with np.load(path) as archive:
            grids["areas"] = archive["areas"]
    return audit_track(case, method, folder, grids, np.tile(exp.days.q_m3_s, 3), 35)


def audit_track(case, method, folder, m, forcing, block_days):
    by = pd.read_csv(folder / "zones_by_seed.csv")
    daily = pd.read_csv(folder / "daily.csv")
    with np.load(folder / "trajectories.npz") as f:
        t = dict(f)
    with np.load(folder / "residents.npz") as f:
        pop = pd.DataFrame(dict(f))
    assert not pop.duplicated(["seed", "id"]).any()
    assert (pop.first_restart_day.eq(0) | pop.first_restart_day.between(3, 105)).all()
    keys = (pop.seed - 42026) * 20 + pop.zone - 1
    for day in (2, 35, 70, 105):
        kept = (pop.first_restart_day == 0) | (pop.first_restart_day > day)
        if day > 2:
            equal(kept, pop[f"held_d{day}"])
            equal(kept, pop[f"cover_d{day}_m"].notna())
        equal(
            np.bincount(keys[kept], minlength=len(by)),
            by["anchor_n" if day == 2 else f"same_d{day}_n"],
        )
    ledger = pd.read_csv(folder / "ledger.csv")
    for seed, part in pop.groupby("seed"):
        hist = np.bincount(part.first_restart_day, minlength=106)
        held = len(part) - np.cumsum(hist[2:])
        equal(held, ledger[(ledger.day >= 2) & (ledger.seed == seed)].persistent_n)
    net = pd.read_csv(
        folder / "by_reach.csv",
        converters=dict.fromkeys(("x0", "y0", "x1", "y1", "from_m", "to_m"), float),
    )
    equal(daily.q_m3_s, forcing)
    rest, same = check_ledger(t, daily)
    segments = 0
    if method != "reach":
        check_flux(folder, m, daily)
        station = check_geometry(t, m, net)
        # The particle domain excludes the solver's buffer beyond each release/exit
        # cut. Its nodal stresses must use only the through-connected interior cells.
        mesh = Triangles(m["xy"], m["cells"], m["s"] < 0, m["s"] >= m["length"])
        m["active"] = np.stack([mesh.route_mask(mask) for mask in m["active"]])
        equal(m["active"].sum(axis=1), pd.read_csv(folder / "flux_projection.csv").connected)
        segments = check_segments(folder, t, m, daily, linear=method == "linear")
    else:
        station = net.from_m.to_numpy()[t["reach"]] + t["offset_m"]
        close(t["distance_m"], station, atol=1e-7)
    check_tables(folder, t, rest, same, net, station, block_days=block_days)
    pop0 = pop[pop.seed == 42026]
    equal(pop0.id, np.flatnonzero(rest[1]))
    close(station[1, rest[1]], pop0.station_m, atol=1e-6)
    return {
        "case": case,
        "method": method,
        "rows": int(t["states"].size),
        "members": len(pop),
        "segments": int(segments),
    }


def check_water(jobs=None, get_case=scenario):
    rows = []
    for case, name in jobs or [
        ("combined", "main"),
        ("early", "control1938"),
        ("relief", "relief"),
        ("aligned1938", "aligned1938"),
        ("aligned1940", "aligned1940"),
    ]:
        exp, path = get_case(case)
        m = read_cells(exp, path)
        tests = pd.read_csv(OUT / f"flow/{name}_balance.csv")
        equal(m["q"], np.sort(tests.q_m3_s.unique()))
        assert len(m["cells"]) == 45018
        close(tests.source_m3, tests.q_m3_s * tests.t_s, rtol=1e-8, atol=1e-9)
        for q, g in tests.groupby("q_m3_s"):
            last = g.tail(3)
            assert last.t_s.iloc[-1] >= 2040 and last.l1_volume_fraction.lt(0.01).all()
            mismatch = abs(last.outflow_m3_s / q - 1).max()
            assert mismatch < 0.005 and g.error_m3.abs().max() < 1e-7 * g.source_m3.iloc[-1]
            rows.append(
                {
                    "case": case,
                    "q_m3_s": q,
                    "max_q_error_pct": mismatch * 100,
                    "max_water_residual_m3": g.error_m3.abs().max(),
                    "volume_change": last.l1_volume_fraction.max(),
                    "duration_s": g.t_s.iloc[-1],
                }
            )
    return pd.DataFrame(rows)


def main(available):
    jobs = list(experiments(available))
    trials = pd.DataFrame([trial(c, m) for c, m in jobs])
    refs = []
    for c, m in jobs:
        if c in SCENES:
            refs.append(full_track(c, m))
    logs = pd.DataFrame(refs)
    print(
        trials.seeds.sum(),
        "replays,",
        trials.rows.sum(),
        "daily ledgers, max residual kg",
        trials.max_residual_kg.max(),
    )
    print(logs.to_string(index=False))
    if not available:
        water = check_water()
        assert (
            len(water) == 138 and len(jobs) == 3 * len(CASES) - 2 and len(logs) == 3 * len(SCENES)
        )
        SUMMARY.mkdir(exist_ok=True, parents=True)
        for k, df in [("replays", trials), ("tracks", logs), ("flows", water)]:
            df.to_csv(SUMMARY / f"verified_{k}.csv", index=False)
        print("Water checks", len(water), "max outlet error %", water.max_q_error_pct.max())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--available", action="store_true", help="Check finished experiments without writing files"
    )
    main(p.parse_args().available)
