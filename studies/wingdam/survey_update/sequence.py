"""Frozen gaps between actual 35-day windows. No particle supply after day two.

The calendar comparison, reversed and repeated shocks all start from the same
1938 record, including the 33 days after release. Numerical time counts only
included days. Off-window flows, bed evolution and transport are omitted.
"""

import argparse
import hashlib
import json
from dataclasses import replace
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
from paired import (
    DAYS,
    METHODS,
    OUT,
    SEEDS,
    by_zone,
    residents,
    save_reference,
    save_residents,
    scenario,
    zone_sizes,
)
from seasons import field_experiment

from goldflow.cycles import DAY, Replay, hydraulics, replay, window_stress
from goldflow.hydrology.streamlines import Triangles
from goldflow.mesh_cycles import read_cells
from goldflow.particles.mesh import prepare_step, track

SOURCE = {1938: "aligned1938", 1939: "combined", 1940: "aligned1940"}
ORDERS = {
    "chronological": (1938, 1939, 1940),
    "swapped": (1938, 1940, 1939),
    "two_large": (1938, 1939, 1939),
    "two_small": (1938, 1940, 1940),
}
FOLDER = OUT / "sequence"
CROSS = OUT / "crossed"
# Hold the gauge history fixed to separate effective terrain from gravel assumptions.
BEDS = ("terrain", "profile")
CONTACTS = ("combined", "fines", "mobile")
CROSSED = {f"{b}_{c}": (b, c) for b in BEDS for c in CONTACTS}
REFERENCE = "terrain_combined"
ACCESS = OUT / "access"
ACCESS_STEPS = (0, 25, 50, 75)  # Full access reuses the unmodified reference runs.


def source(year, treatment=None):
    """Read the verified fields for one year and apply the indicated host model."""
    if treatment is None or treatment == REFERENCE:
        return scenario(SOURCE[year])
    bed, host = CROSSED[treatment]
    a = field_experiment(year, relief=bed == "profile")
    specimen, _ = scenario(host)
    cfg = a.config.model_copy(
        update={
            "host_profile": specimen.config.host_profile,
            "surface_classes": specimen.config.surface_classes,
        }
    )
    assert a.base == specimen.base and a.config.host_profile == cfg.host_profile
    filename = cfg.hydraulic_file.stem
    cells = "cells.npz" if filename == "fields" else f"{filename}_cells.npz"
    return replace(a, config=cfg, bed=specimen.bed), OUT / "flow" / cells


def directory(order, method, treatment=None, access_pct=None):
    if access_pct is not None:
        bed, contact = CROSSED[treatment]
        if (order, method, contact) != (
            "chronological",
            "linear",
            "combined",
        ) or access_pct not in ACCESS_STEPS:
            raise ValueError("Access test requires coarse gravel and a supported access level")
        return ACCESS / f"{bed}_{access_pct}"
    if treatment is None or treatment == REFERENCE:
        return FOLDER / order / method
    if order != "chronological" or method != "linear" or treatment not in CROSSED:
        raise ValueError("Only the calendar sequence with continuous shear is crossed")
    return CROSS / treatment


@lru_cache(None)
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def build(order, method, treatment=None):
    """Combine the original solutions. Check identical mesh and fields on common discharges."""
    years = ORDERS[order]
    exp, _ = source(years[0], treatment)
    params = exp.base.particles.model_copy(update={"release_window_s": exp.config.release_window_s})
    fields = {}
    records = []
    common = None
    proofs = {}
    for year in sorted(set(years)):
        a, path = source(year, treatment)
        assert a.base == exp.base and a.bed == exp.bed and a.crs == exp.crs
        cells = read_cells(a, path)
        with np.load(path) as f:
            cells["z"] = f["z"]
        if common is None:
            common = cells
            mesh = Triangles(
                cells["xy"], cells["cells"], cells["s"] < 0, cells["s"] >= cells["length"]
            )
        else:
            for key in ("origin", "xy", "cells", "r", "s", "length", "z"):
                np.testing.assert_array_equal(common[key], cells[key])
        proofs[str(year)] = {
            k: digest(p)
            for k, p in {
                "cells": path,
                "fields": a.config.hydraulic_file,
                "gauge": a.config.daily_file,
                "profile": a.config.host_profile,
                "base": a.config.base_config,
            }.items()
        }
        hydraulic = hydraulics(a)
        for q, hyd in zip(a.days.q_m3_s, hydraulic, strict=True):
            i = np.searchsorted(cells["q"], q)
            assert q == cells["q"][i]
            values = tuple(cells[k][i] for k in ("active", "h", "hu", "hv", "tau"))
            if q in fields:
                prev, old = fields[q]
                for x, y in zip(values, old, strict=True):
                    np.testing.assert_array_equal(x, y)
                for k in ("shear_pa", "discharge_m3_s", "depth_m", "velocity_m_s"):
                    np.testing.assert_array_equal(getattr(hyd, k), getattr(prev, k))
            else:
                fields[q] = hyd, values
    for n, year in enumerate(years, 1):
        a, _ = source(year, treatment)
        records.append(a.days.assign(window=n, source_year=year))
    daily = pd.concat(records, ignore_index=True)
    q = daily.q_m3_s.to_numpy()
    assert len(daily) == 105 and exp.anchor == 1 and exp.config.release_window_s == 2 * DAY
    # First rise at or after a block transition. Day numbering in the archive starts at 1.
    refresh = tuple(k + int(np.flatnonzero(np.diff(q[k - 1 : k + 35]) > 0)[0]) for k in (35, 70))
    daily["renew"] = daily.index.isin(refresh)
    # A single schedule, with an explicit year and window on each source day.
    exp = replace(exp, config=exp.config.model_copy(update={"blocks": 1}), days=daily)
    flows = [fields[x][0] for x in q]
    tau = window_stress(exp.network, np.array([h.shear_pa for h in flows]), exp.config.scour_span_m)
    steps = {}
    if method != "reach":
        for v in sorted(fields):
            steps[v] = prepare_step(
                mesh, *fields[v][1], v, params, linear_stress=method == "linear"
            )
    return exp, common, mesh, params, flows, tau, refresh, steps, proofs


def restrict_access(exp, percent):
    """Uncalibrated fraction of otherwise geometrically open contacts."""
    if percent not in ACCESS_STEPS or exp.bed.open_fraction != 1 or exp.bed.pockets:
        raise ValueError("Access tests start from the open gravel model without rock slots")
    settings = {"open_fraction": percent / 100}
    return replace(
        exp, bed=exp.bed.model_copy(update=settings), config=exp.config.model_copy(update=settings)
    )


def simulate(order, method, treatment=None, single=None, access_pct=None):
    if access_pct is not None and treatment is None:
        treatment = REFERENCE
    base_directory = directory(order, method, treatment, access_pct)
    target = single if single is not None else base_directory
    if single is not None and target.exists() and (not target.is_dir() or any(target.iterdir())):
        raise ValueError("Choose an empty output directory for the single release")
    target.mkdir(exist_ok=True, parents=True)
    trials = 1 if single is not None else SEEDS
    a, m, mesh, params, flows, tau, renew, steps, proofs = build(order, method, treatment)
    if access_pct is not None:
        a = restrict_access(a, access_pct)
    sequence = [steps[q] for q in a.days.q_m3_s] if steps else []
    if steps:
        pd.DataFrame([f.direction.diagnostics for f in steps.values()]).to_csv(
            target / "flux_projection.csv", index=False
        )
    base = OUT / "runs/aligned1938" / method
    same_start = single is None and treatment in (None, REFERENCE) and access_pct is None
    if same_start:
        with np.load(base / "residents.npz") as f:
            original = pd.DataFrame(dict(f))
    a.days.to_csv(target / "schedule.csv", index=False)
    tables = []
    members = []
    ledgers = []
    size = []
    for i in range(trials):
        seed = a.base.project.random_seed + i
        if sequence:
            planar = track(
                mesh,
                m["origin"],
                m["r"],
                a.network,
                sequence,
                [DAY] * 105,
                params,
                a.bed,
                seed,
                scour_shear_pa=tau,
                refresh_steps=renew,
                examples_per_size=4 if not i else 0,
                mesh_crs=a.crs,
            )
            r = Replay(a, flows, tau, planar.trace)
        else:
            planar = None
            r = replay(a, flows=flows, seed=seed, refresh_steps=renew)
        table = r.daily()
        assert table.mass_error_kg.abs().max() < 1e-11 and not table.rock_n.any()
        u = residents(seed, planar, r)
        if same_start:
            v = original[original.seed == seed].reset_index(drop=True)
            names = [
                "seed",
                "id",
                "x_m",
                "y_m",
                "diameter_mm",
                "zone",
                "station_m",
                "held_d35",
                "anchor_cover_m",
                "cover_d35_m",
            ]
            pd.testing.assert_frame_equal(u[names], v[names], check_exact=True)
            np.testing.assert_array_equal(
                u.first_restart_day.where(u.first_restart_day <= 35, 0),
                v.first_restart_day.where(v.first_restart_day <= 35, 0),
            )
        members.append(u)
        tables.append(by_zone(r, DAYS).assign(seed=seed))
        ledgers.append(table.assign(seed=seed))
        size.append(zone_sizes(r, 105).assign(seed=seed))
        if not i:
            save_reference(target, planar, r, DAYS)
        if not i and same_start:
            with (
                np.load(base / "trajectories.npz") as ref,
                np.load(target / "trajectories.npz") as run,
            ):
                for k in ref:
                    if k == "motion_s":
                        continue
                    np.testing.assert_array_equal(
                        ref[k][:35]
                        if ref[k].ndim == 2 or ref[k].ndim == 3 or k == "times_s"
                        else ref[k],
                        run[k][:35]
                        if run[k].ndim == 2 or run[k].ndim == 3 or k == "times_s"
                        else run[k],
                    )
        if i % 4 == 0 or i == trials - 1:
            print(order, method, seed, int(table.persistent_n.iloc[-1]), flush=True)
    save_residents(target, members)
    for key, rows in [("ledger", ledgers), ("zones_by_seed", tables), ("sizes_by_zone", size)]:
        pd.concat(rows, ignore_index=True).to_csv(target / (key + ".csv"), index=False)
    manifest = {
        "years": ORDERS[order],
        "method": method,
        "inputs": proofs,
        "seeds": trials,
        "first_seed": a.base.project.random_seed,
        "renewal_days": [i + 1 for i in renew],
        "off_window_policy": "Freeze all state, advance zero time, no added supply",
    }
    if access_pct is not None:
        manifest["assumed_access_pct"] = access_pct
    if treatment:
        manifest["treatment"] = treatment
        manifest["bed"], manifest["contact"] = CROSSED[treatment]
    (target / "experiment.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", choices=ORDERS)
    parser.add_argument("--method", choices=METHODS)
    parser.add_argument(
        "--cross",
        choices=["all", *list(CROSSED)[1:]],
        help="Vary bed and gravel jointly, calendar order only",
    )
    parser.add_argument(
        "--single",
        type=Path,
        metavar="OUTPUT",
        help="Write one 5,000-parcel release into an empty directory. Defaults to calendar order and continuous shear.",
    )
    parser.add_argument(
        "--access-pct",
        type=int,
        choices=ACCESS_STEPS,
        help="Restrict access to gravel pores in the 1938–40 run. Use --cross profile_combined for the alternative channel.",
    )
    arg = parser.parse_args()
    if arg.access_pct is not None:
        if arg.order or arg.method or arg.cross not in (None, "profile_combined"):
            parser.error("Use --access-pct on its own or with --cross profile_combined")
        simulate("chronological", "linear", arg.cross or REFERENCE, arg.single, arg.access_pct)
        raise SystemExit
    if arg.single is not None:
        if arg.cross == "all" or (arg.cross and (arg.method or arg.order)):
            parser.error("With --single, select one --cross case or use --order and --method")
        simulate(arg.order or "chronological", arg.method or "linear", arg.cross, arg.single)
        zones = pd.read_csv(arg.single / "zones.csv")
        print("One simulated release. Only moved grains at rest on day 2 enter this count.")
        print(
            zones.loc[
                zones.zone.isin([8, 18]),
                ["zone", "anchor_n", "same_d35_n", "same_d70_n", "same_d105_n"],
            ].to_string(index=False)
        )
        raise SystemExit
    if arg.cross:
        if arg.order or arg.method:
            parser.error("Use --cross on its own")
        for treatment in list(CROSSED)[1:] if arg.cross == "all" else [arg.cross]:
            simulate("chronological", "linear", treatment)
        raise SystemExit
    if arg.order and arg.order != "chronological" and arg.method not in (None, "linear"):
        parser.error(
            "Archived alternate orders use linear shear. Use --single for other routing methods."
        )
    for order in [arg.order] if arg.order else ORDERS:
        for method in METHODS if order == "chronological" else ("linear",):
            if arg.method in (None, method):
                simulate(order, method)
