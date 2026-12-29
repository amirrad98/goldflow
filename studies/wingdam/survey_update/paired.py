"""Controlled flood replays. Every design holds the supplied water record and source fixed
unless explicitly varied. Run from studies/wingdam with the package installed.
"""

import argparse
import hashlib
import json
import sys
import time
from dataclasses import asdict, dataclass, replace
from pathlib import Path

import numpy as np
import pandas as pd

from goldflow.cycles import hydraulics, load_experiment, read_days, replay
from goldflow.mesh_cycles import trajectories
from goldflow.particles.texture import ContactTexture, SurfaceClass

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
OUT = STUDY.parents[1] / "outputs/wingdam_surveys"
PRIOR = OUT.parent / "wingdam_cycles"
sys.path.insert(0, str(STUDY))
from hydro2d.routes import save_reference, save_residents
from scripts.floods import bins, by_zone
from seasons import aligned

SEEDS = 16
METHODS = ("reach", "cell", "linear")
DAYS = (2, 3, 16, 20, 28, 29, 35, 70, 105)
ZONES = (8, 18)
SCENES = ("combined", "relief", "aligned1938", "aligned1940")


@dataclass(frozen=True)
class Design:
    label: str
    surface: str = "area"
    profile: str = "site5_card"
    classes: str = "coarse"
    host: str = "host_d50_m"
    temperature: str = "default"
    renew: bool = True
    source: str = "upstream"
    openings: float = 1.0
    year: int = 1939
    stable: bool = False


CASES = {
    "original": Design("Previous model", "point", "legacy", "median"),
    "terrain": Design("Area mean only", "area", "legacy", "median"),
    "interpolate": Design("Interpolate classes, one size", profile="framework", classes="median"),
    "mixture4": Design("2021 samples · 4 mm limit", profile="framework"),
    "mixture2": Design("2021 samples · 2 mm limit", profile="baseline2"),
    "combined": Design("1995 + 2021 · card location"),
    "other_location": Design("1995 + 2021 · fisheries location", profile="site5_fiss"),
    "omit_59503": Design("Withhold Zone 08 site", profile="omit_59503"),
    "geo": Design("2021 geographic coordinates", profile="geo"),
    "stable": Design("Only stable gravel admits grains", stable=True),
    "fines": Design("Fines block pore entry", classes="mineral"),
    "mobile": Design("Include fines in scour and entry", classes="mineral", host="mineral_m"),
    "closed": Design("All pore access closed", openings=0),
    "fixed": Design("Same scour susceptibility", renew=False),
    "spread": Design("Distributed release", source="distributed"),
    "temp95": Design("September water · 11.5 °C", temperature="Site 5"),
    "temp_up": Design("Spring water · 2.5 °C", temperature="E214328"),
    "temp_down": Design("Spring water · 2.0 °C", temperature="E213284"),
    "spring": Design("Spring 2018 · daily temperatures", temperature="LIG001"),
    "point": Design("Updated gravel · cell centre", surface="point"),
    "lower": Design("Updated gravel · lowered bed", surface="cut"),
    "relief": Design("Historical profile shapes · 0.30 m relief", surface="relief"),
    "relief_spring": Design(
        "Profile shapes and spring temperatures", surface="relief", temperature="LIG001"
    ),
    "coarse": Design("Updated gravel · coarser mesh", surface="coarse"),
    "fine": Design("Updated gravel · finer mesh", surface="fine"),
    "early_original": Design(
        "1938 · previous model", "point", "legacy", "median", year=1938, renew=False
    ),
    "early": Design("1938 · updated model", year=1938, renew=False),
    "aligned1938": Design("1938 · crest on day 20", year=1938),
    "aligned1940": Design("1940 · crest on day 20", year=1940),
}


def scenario(case):
    d = CASES[case]
    if case.startswith("aligned"):
        return aligned(d.year), OUT / f"flow/{case}_cells.npz"
    a = load_experiment(STUDY / ("cycles.yaml" if d.year == 1939 else "control1938.yaml"))
    config = a.config
    if d.year == 1938:
        file = "control1938.csv"
        cells = "control1938_cells.npz"
    elif d.surface in ("point", "area"):
        file = "fields.csv"
        cells = "cells.npz"
    else:
        file = d.surface + ".csv"
        cells = d.surface + "_cells.npz"
    fresh = d.surface in {"area", "relief"}
    source = OUT / "flow" if fresh else STUDY / "hydro2d"
    path = (OUT if fresh else PRIOR) / "flow" / cells
    profile = (
        STUDY / "bed_profiles.csv"
        if d.profile == "legacy"
        else HERE / "gravel" / (d.profile + ".csv")
    )
    data = pd.read_csv(profile)
    np.testing.assert_array_equal(data.reach, np.arange(len(a.network.start)))
    np.testing.assert_allclose(
        data.centre_m, (a.stations[:-1] + a.stations[1:]) / 2, atol=1e-6, rtol=0
    )
    assert data.evidence.str.strip().ne("").all() and data.evidence.notna().all()
    classes = None
    texture = None
    if d.classes != "median":
        low = 0.004 if d.profile == "framework" else 0.002
        cols = [
            SurfaceClass(fraction_column=d.classes + "_pebble", lower_m=low, upper_m=0.064),
            SurfaceClass(fraction_column=d.classes + "_cobble", lower_m=0.064, upper_m=0.256),
        ]
        if d.classes == "mineral":
            cols.append(SurfaceClass(fraction_column="mineral_fines"))
        classes = tuple(cols)
        texture = ContactTexture.read(data, classes)
    bed = a.bed.model_copy(
        update={
            "texture": texture,
            "host_d50_m": tuple(data[d.host]),
            "open_fraction": d.openings,
            "require_stable_gravel": d.stable,
        }
    )
    assert np.isfinite(data[d.host]).all() and data[d.host].gt(0).all()
    assert len(bed.pockets) == 0
    cfg = config.model_copy(
        update={
            "host_profile": profile,
            "hydraulic_file": source / file,
            "surface_classes": classes,
            "refresh_between_blocks": d.renew and d.year == 1939,
            "open_fraction": d.openings,
            "require_stable_gravel": d.stable,
        }
    )
    nu = a.base.particles.kinematic_viscosity_m2_s
    if d.temperature == "LIG001":
        cfg.viscosity_file = HERE / "temperature/forcing.csv"
        a = replace(a, days=read_days(cfg))
    elif d.temperature != "default":
        temps = pd.read_csv(HERE / "viscosity.csv").set_index("site")
        nu = float(temps.at[d.temperature, "nu_m2_s"])
    particle = a.base.particles.model_copy(update={"kinematic_viscosity_m2_s": nu})
    if d.source == "distributed":
        particle = particle.model_copy(update={"source_reaches": list(range(len(a.network.start)))})
    a = replace(a, bed=bed, config=cfg, base=a.base.model_copy(update={"particles": particle}))
    if case == "combined":
        configured = load_experiment(HERE / "replay.yaml")
        if a.bed != configured.bed or a.config != configured.config or a.base != configured.base:
            raise ValueError("Study definition and CLI configuration differ")
    return a, path


def simulate(exp, path, folder, method, n):
    if method == "reach":
        fields = hydraulics(exp)
        for j in range(n):
            seed = exp.base.project.random_seed + j
            yield seed, None, replay(exp, flows=fields, seed=seed)
    else:
        yield from trajectories(exp, path, folder, n, linear_stress=method == "linear")


def group_sizes(sizes_mm, diameter_m):
    """Use the exact SI conversion at release and combine repeated nominal sizes."""
    sizes = np.unique(np.asarray(sizes_mm, dtype=float))
    released = sizes * 0.001
    ix = np.searchsorted(released, diameter_m)
    if np.any(ix >= len(sizes)) or not np.array_equal(released[ix], diameter_m):
        raise ValueError("Found a diameter outside the configured size classes")
    return sizes, ix


def zone_sizes(r, end):
    t = r.trace
    a = r.exp.anchor
    initial = t.resting(a)
    zone = bins(r.exp, t, a)
    size, ix = group_sizes(r.exp.base.particles.diameters_mm, t.particles.diameter_m)
    n = len(size)

    def count(day):
        mask = t.persisted(a, day - 1) if day != 2 else initial
        return np.bincount((zone * n + ix)[mask], minlength=20 * n)

    return pd.DataFrame(
        {
            "zone": np.repeat(np.arange(1, 21), n),
            "diameter_mm": np.tile(size, 20),
            "eligible": count(2),
            "held": count(end),
        }
    )


def residents(seed, planar, r):
    """Day-2 population and the first restart of every member, including within-day moves."""
    t, a = r.trace, r.exp.anchor
    ids = np.flatnonzero(t.resting(a))
    interval = t.remobilizations[a + 1 :, ids] != t.remobilizations[a, ids]
    first = np.where(interval.any(axis=0), interval.argmax(axis=0) + a + 2, 0)
    reach = t.reach[a, ids]
    net = r.exp.network
    frac = t.offset_m[a, ids] / net.length_m[reach]
    xy = (
        net.start[reach] + frac[:, None] * (net.end - net.start)[reach]
        if planar is None
        else planar.xy[a, ids]
    )
    data = pd.DataFrame(
        {
            "seed": seed,
            "id": ids,
            "x_m": xy[:, 0],
            "y_m": xy[:, 1],
            "station_m": r.exp.stations[reach] + t.offset_m[a, ids],
            "zone": bins(r.exp, t, a)[ids] + 1,
            "diameter_mm": t.particles.diameter_m[ids] * 1000,
            "first_restart_day": first,
            "anchor_cover_m": t.cover_m[a, ids],
        }
    )
    for day in (35, 70, 105):
        held = t.persisted(a, day - 1)
        np.testing.assert_array_equal(held[ids], (first == 0) | (first > day))
        data[f"held_d{day}"] = held[ids]
        data[f"cover_d{day}_m"] = np.where(held[ids], t.cover_m[day - 1, ids], np.nan)
        if planar is not None:
            np.testing.assert_array_equal(planar.xy[a, held], planar.xy[day - 1, held])
    return data


def one(case, method, n=SEEDS):
    d = CASES[case]
    t0 = time.monotonic()
    if d.source == "distributed" and method != "reach":
        raise ValueError("Distributed release requires reach routing")
    folder = OUT / "runs" / case / method
    folder.mkdir(exist_ok=True, parents=True)
    a, mesh = scenario(case)
    hist = []
    trials = []
    weights = []
    members = []
    ref = case in SCENES
    days = DAYS if a.config.blocks == 3 else DAYS[:5]
    for j, (seed, planar, r) in enumerate(simulate(a, mesh, folder, method, n)):
        tab = r.daily()
        hist.append(
            tab[
                [
                    "day",
                    "persistent_n",
                    "rest_n",
                    "exited_n",
                    "moving_n",
                    "buried_n",
                    "never_moved_n",
                    "remobilizations",
                    "entries",
                    "burials",
                    "exposures",
                    "mass_error_kg",
                ]
            ].assign(seed=seed)
        )
        if tab.rock_n.any() or tab.captures.any() or tab.escapes.any():
            raise ArithmeticError("Unobserved modern slot assigned")
        t = r.trace
        by = by_zone(r, days)
        init = t.resting(1)
        idx = bins(a, t, 1)
        if a.config.blocks == 3:
            end = 34
            # Later cohort, including both day-2 survivors and subsequent arrivals.
            loc = bins(a, t, end)
            by["spring_held_n"] = np.bincount(loc[t.persisted(end, 104)], minlength=20)
        held = t.persisted(1, days[-1] - 1)
        by["held_covered_n"] = np.bincount(idx[held & (t.cover_m[-1] > 0)], minlength=20)
        by["anchor_covered_n"] = np.bincount(idx[init & (t.cover_m[1] > 0)], minlength=20)
        trials.append(by.assign(seed=seed))
        weights.append(zone_sizes(r, days[-1]).assign(seed=seed))
        if ref:
            members.append(residents(seed, planar, r))
        if ref and j == 0:
            save_reference(folder, planar, r)
        if j == 0 or (j + 1) % 4 == 0:
            print(
                case,
                method,
                seed,
                "held",
                held.sum(),
                "time",
                round(time.monotonic() - t0, 1),
                flush=True,
            )
    if members:
        save_residents(folder, members)
    daily = pd.concat(hist, ignore_index=True)
    daily.to_csv(folder / "ledger.csv", index=False)
    pd.concat(weights, ignore_index=True).to_csv(folder / "sizes_by_zone.csv", index=False)
    pd.concat(trials, ignore_index=True).to_csv(folder / "zones_by_seed.csv", index=False)

    def sha(p):
        return hashlib.sha256(p.read_bytes()).hexdigest()

    meta = {
        "case": case,
        "method": method,
        "design": asdict(d),
        "seeds": n,
        "first_seed": a.base.project.random_seed,
        "kinematic_viscosity_m2_s": (
            a.days.nu_m2_s.tolist()
            if a.config.viscosity_file
            else a.base.particles.kinematic_viscosity_m2_s
        ),
        "fractions": [v.model_dump() for v in a.config.surface_classes or ()],
        "input_hashes": {
            "profile": sha(a.config.host_profile),
            "reach_fields": sha(a.config.hydraulic_file),
            "daily": sha(a.config.daily_file),
            "mesh": sha(mesh),
            "base": sha(a.config.base_config),
            **({"viscosity": sha(a.config.viscosity_file)} if a.config.viscosity_file else {}),
        },
    }
    (folder / "experiment.json").write_text(json.dumps(meta, indent=2) + "\n")
    print("Done", case, method, len(trials), daily.mass_error_kg.abs().max(), flush=True)


def methods(case):
    return METHODS if CASES[case].source == "upstream" else ("reach",)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cases", nargs="*", choices=list(CASES) + ["all"], default=["all"])
    parser.add_argument("--methods", nargs="+", choices=METHODS, default=METHODS)
    args = parser.parse_args()
    for c in CASES if args.cases == ["all"] else args.cases:
        for m in args.methods:
            if m in methods(c):
                one(c, m)
