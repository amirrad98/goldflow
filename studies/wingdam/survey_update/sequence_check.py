"""Verify the same releases across five different histories and count common survivors."""

import json
from functools import lru_cache

import numpy as np
import pandas as pd
from numpy.testing import assert_array_equal as equal
from paired import METHODS, OUT, SEEDS, ZONES
from sequence import CROSSED, FOLDER, ORDERS, REFERENCE, digest, directory, source
from verify import audit_track

from goldflow.mesh_cycles import read_cells


@lru_cache(None)
def fields(y, profile):
    e, p = source(y, "profile_combined" if profile else None)
    m = read_cells(e, p)
    with np.load(p) as f:
        m["areas"] = f["areas"]
    return m


def combined_mesh(years, profile=False):
    archive = {}
    for year in set(years):
        m = fields(year, profile)
        for i, q in enumerate(m["q"]):
            archive[q] = {k: m[k][i] for k in ["active", "h", "hu", "hv", "tau"]}
    qs = np.array(sorted(archive))
    return dict(m, q=qs, **{k: np.stack([archive[q][k] for q in qs]) for k in archive[qs[0]]})


def verify(order, method, treatment=None, access_pct=None):
    years = ORDERS[order]
    path = directory(order, method, treatment, access_pct)
    base = OUT / "runs/aligned1938" / method
    info = json.loads((path / "experiment.json").read_text())
    assert info["years"] == list(years) and info["method"] == method
    assert info["seeds"] == 16 and info["first_seed"] == 42026
    assert info.get("assumed_access_pct") == access_pct
    crossed = access_pct is not None or treatment not in (None, REFERENCE)
    profile = crossed and CROSSED[treatment][0] == "profile"
    if crossed:
        assert info["treatment"] == treatment
        assert CROSSED[treatment] == (info["bed"], info["contact"])
    for year in set(years):
        exp, p = source(year, treatment)
        expected = {
            "cells": p,
            "fields": exp.config.hydraulic_file,
            "daily": exp.config.daily_file,
            "profile": exp.config.host_profile,
            "base": exp.config.base_config,
        }
        expected["gauge"] = expected.pop("daily")
        assert info["inputs"][str(year)] == {k: digest(v) for k, v in expected.items()}
    schedule = pd.read_csv(path / "schedule.csv", keep_default_na=False)
    agency = pd.read_csv(OUT / "flow/aligned_gauge.csv", keep_default_na=False)
    q = pd.concat([agency[agency.window == y] for y in years], ignore_index=True)
    for col in ["date", "station", "q_m3_s", "flag"]:
        equal(schedule[col], q[col])
    equal(schedule.window, np.repeat([1, 2, 3], 35))
    equal(schedule.source_year, q.window)
    rising = np.flatnonzero(q.q_m3_s.diff().to_numpy() > 0)
    reset = [1 + int(rising[rising >= i][0]) for i in (35, 70)]
    equal(reset, info["renewal_days"])
    equal(reset, 1 + np.flatnonzero(schedule.renew))
    log = pd.read_csv(path / "ledger.csv")
    by = pd.read_csv(path / "zones_by_seed.csv")
    grain = pd.read_csv(path / "sizes_by_zone.csv")
    equal(log.day, np.tile(np.arange(1, 106), SEEDS))
    equal(log.seed, np.repeat(42026 + np.arange(SEEDS), 105))
    equal(log.q_m3_s, np.tile(q.q_m3_s, SEEDS))
    equal(log.forcing_date, np.tile(q.date, SEEDS))
    equal(log.renew, np.tile(schedule.renew, SEEDS))
    equal(log.flag.astype("string").fillna("").to_numpy(dtype=str), np.tile(q.flag, SEEDS))
    names = ["unreleased", "never_moved", "moving", "surface", "buried", "rock", "exited"]
    n = log[[k + "_n" for k in names]].values
    mass = log[[k + "_kg" for k in names]].values
    equal(n.sum(axis=1), 5000)
    np.testing.assert_allclose(mass, n / 5000, rtol=0, atol=1e-12)
    assert n.min() >= 0 and not log.rock_n.any() and log.mass_error_kg.abs().max() < 1e-11
    if access_pct == 0:
        assert not log.entries.any()
    equal((log.depositions - log.remobilizations).groupby(log.seed).cumsum(), log.rest_n)
    equal((log.burials - log.exposures).groupby(log.seed).cumsum(), log.buried_n)
    assert log.groupby("seed").exited_n.diff().dropna().ge(0).all()
    equal(by.seed, np.repeat(42026 + np.arange(SEEDS), 20))
    equal(by.zone, np.tile(np.arange(1, 21), SEEDS))
    equal(by.anchor_n, grain.eligible.to_numpy().reshape(-1, 5).sum(axis=1))
    equal(by.same_d105_n, grain.held.to_numpy().reshape(-1, 5).sum(axis=1))
    if not crossed:
        reference = pd.read_csv(base / "ledger.csv")
        pd.testing.assert_frame_equal(
            reference[reference.day <= 35],
            log.loc[log.day <= 35, reference.columns],
            check_exact=True,
        )
    m = combined_mesh(years, profile) if method != "reach" else None
    audit = audit_track(treatment or order, method, path, m, q.q_m3_s, 105)
    audit["seeds"] = SEEDS
    audit["max_mass_error_kg"] = log.mass_error_kg.abs().max()
    audit["renewal_days"] = ",".join(map(str, reset))
    return audit


def residents(path):
    with np.load(path / "residents.npz") as f:
        d = pd.DataFrame(dict(f)).set_index(["seed", "id"])
    assert d.index.is_unique
    return d


def scores(path, name, method):
    tab = pd.read_csv(path / "zones_by_seed.csv")
    means = tab.groupby("zone")[
        ["anchor_n", "same_d35_n", "same_d70_n", "same_d105_n", "rest_d105_n"]
    ].mean()
    means.columns = ["day2", "day35", "day70", "day105", "all_rest105"]
    means["rank"] = means.day105.rank(ascending=False, method="min").where(means.day105 > 0)
    means["held_pct"] = 100 * means.day105 / means.day2.replace(0, np.nan)
    means["after_first_pct"] = 100 * means.day105 / means.day35.replace(0, np.nan)
    return means.reset_index().assign(order=name, method=method)


def main():
    audit = []
    tables = []
    for order in ORDERS:
        for method in METHODS if order == "chronological" else ("linear",):
            audit.append(verify(order, method))
            tables.append(scores(FOLDER / order / method, order, method))
            print("Checked", order, method, flush=True)
    pd.DataFrame(audit).to_csv(FOLDER / "verified.csv", index=False)
    init = OUT / "runs/aligned1938/linear"
    tables.append(scores(init, "repeated1938", "linear"))
    baseline = residents(init)
    tracking = baseline[
        ["zone", "x_m", "y_m", "station_m", "diameter_mm", "anchor_cover_m", "held_d35"]
    ].copy()
    for order in ORDERS:
        other = residents(FOLDER / order / "linear")
        pd.testing.assert_frame_equal(
            other[tracking.columns[:7]], tracking.iloc[:, :7], check_exact=True
        )
        tracking[order] = other.held_d105
    tracking["repeated1938"] = baseline.held_d105
    tracking["in_all_five"] = tracking[list(ORDERS) + ["repeated1938"]].all(axis=1)
    tracking["both_orders"] = tracking.chronological & tracking.swapped
    tracking["both_orders_count"] = tracking.chronological.astype(int) + tracking.swapped.astype(
        int
    )
    tracking["chronological_cover_m"] = residents(FOLDER / "chronological/linear").cover_d105_m
    tracking.to_csv(FOLDER / "identity.csv.gz", compression={"method": "gzip", "mtime": 0})
    shared = tracking.groupby("zone")[
        ["held_d35", *ORDERS, "repeated1938", "in_all_five", "both_orders"]
    ].sum()
    shared["eligible"] = tracking.groupby("zone").size()
    shared["pct_all"] = 100 * shared.in_all_five / shared.eligible
    shared["pct_chrono_in_both"] = (
        100 * shared.both_orders / shared.chronological.replace(0, np.nan)
    )
    shared["pct_chrono_in_all"] = 100 * shared.in_all_five / shared.chronological.replace(0, np.nan)
    shared.to_csv(FOLDER / "intersection.csv")
    data = pd.concat(tables, ignore_index=True)
    data.to_csv(FOLDER / "summary.csv", index=False)
    for branch in [*ORDERS, "repeated1938"]:
        f = data[(data.order == branch) & (data.method == "linear")].set_index("zone")
        equal(f.day105 * SEEDS, shared[branch])
    print(data[data.zone.isin(ZONES)].round(3).to_string(index=False))
    print(shared.loc[list(ZONES)].round(3).to_string())


if __name__ == "__main__":
    main()
