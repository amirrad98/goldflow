"""Continuous parcel tracking and sensitivity analysis on Lightning Creek.

Run after the measured inputs and the ANUGA field tables have been prepared.
All inventories refer to the same single normalized release, never to a grade.
"""

import argparse
import hashlib
import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd

from goldflow.core.models import HydraulicField, State
from goldflow.cycles import hydraulics, load_experiment, read_days, replay, window_stress
from goldflow.hydrology import solve
from goldflow.hydrology.unstructured import import_fields
from goldflow.particles import critical_shear
from goldflow.particles.mixing import flux_mixed_rates
from goldflow.particles.physics import restart_rate

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT.parents[1] / "outputs" / "wingdam_cycles"
sys.path.insert(0, str(ROOT))
from flood_evidence.sections import field as widening
from hydro2d.coupling import NODES

DAYS = (2, 3, 16, 20, 28, 29, 35, 70, 105)
ZONES = 20


def bins(e, t, k):
    station = e.stations[t.reach[k]] + t.offset_m[k]
    return np.minimum(ZONES - 1, np.floor(station * ZONES / e.stations[-1]).astype(int))


def by_zone(r, days=DAYS):
    e, t = r.exp, r.trace
    edges = np.linspace(0, e.stations[-1], ZONES + 1)
    out = pd.DataFrame({"zone": np.arange(1, ZONES + 1), "from_m": edges[:-1], "to_m": edges[1:]})
    origin = bins(e, t, e.anchor)
    initial = t.resting(e.anchor)

    def count(index, mask):
        return np.bincount(index[mask], minlength=ZONES)

    out["anchor_n"] = count(origin, initial)
    for d in days[1:]:
        k = d - 1
        ids = t.persisted(e.anchor, k)
        out[f"same_d{d}_n"] = count(origin, ids)
        out[f"rest_d{d}_n"] = count(bins(e, t, k), t.resting(k))
    for d in sorted(set(days) & {35, 70, 105, days[-1]}):
        out[f"survival_d{d}"] = out[f"same_d{d}_n"] / out.anchor_n.replace(0, np.nan)
        out[f"other_d{d}_n"] = out[f"rest_d{d}_n"] - out[f"same_d{d}_n"]
    return out


def by_size(r, days=DAYS):
    e, t = r.exp, r.trace
    placed = (t.states == State.DEPOSITED) & (t.distance_m == 0)
    pickups = placed[:-1] & (t.distance_m[1:] > 0)
    rows = []
    for d in days:
        i = d - 1
        keep = t.persisted(e.anchor, i)
        for mm in e.base.particles.diameters_mm:
            p = t.particles.diameter_m == mm * 0.001
            pool = t.resting(e.anchor) & p
            retained = (keep & p).sum()
            rows.append(
                {
                    "day": d,
                    "diameter_mm": mm,
                    "initial_n": p.sum(),
                    "anchor_n": pool.sum(),
                    "persistent_n": retained,
                    "survival": retained / pool.sum() if pool.any() else np.nan,
                    "rest_n": (t.resting(i) & p).sum(),
                    "buried_n": (t.cover_m[i, p] > 0).sum(),
                    "exited_n": (t.states[i, p] == State.EXITED).sum(),
                    "distance_mean_m": t.distance_m[i, p].mean(),
                    "exposures": t.exposures[i, p].sum(),
                    "remobilizations": t.remobilizations[i, p].sum() - pickups[:i, p].sum(),
                }
            )
    return pd.DataFrame(rows)


def day_series(r):
    t, e = r.trace, r.exp
    rows = []
    classes = np.searchsorted(
        np.asarray(e.base.particles.diameters_mm) * 0.001, t.particles.diameter_m
    )
    for k in range(len(t.times_s)):
        z = bins(e, t, k)
        old = t.persisted(e.anchor, k) if k >= e.anchor else np.zeros(len(z), bool)
        rest = t.resting(k)

        def count(mask, z=z):
            return np.bincount((classes * ZONES + z)[mask], minlength=ZONES * 5)

        rows.append(
            pd.DataFrame(
                {
                    "day": 1 + k,
                    "zone": np.tile(np.arange(1, ZONES + 1), 5),
                    "diameter_mm": np.repeat(e.base.particles.diameters_mm, ZONES),
                    "persistent_n": count(old) if k >= e.anchor else pd.NA,
                    "rest_n": count(rest),
                    "buried_n": count(rest & (t.cover_m[k] > 0)),
                }
            )
        )
    return pd.concat(rows, ignore_index=True)


def rock_screen(r):
    """Threshold for an already fitted grain at an uncovered rim, independent of slot density."""
    e = r.exp
    peaks = np.stack([f.shear_pa for f in r.flows]).max(axis=0)
    rows = []
    for mm in e.base.particles.diameters_mm:
        critical = critical_shear(mm * 0.001, e.base.particles.density_kg_m3)
        limit = np.minimum(1, critical / peaks)
        rows.append(
            pd.DataFrame(
                {
                    "reach": np.arange(len(peaks)),
                    "diameter_mm": mm,
                    "critical_pa": critical,
                    "peak_pa": peaks,
                    "max_transmission": limit,
                    "minimum_shear_reduction_pct": 100 * (1 - limit),
                    "evidence": "conditional only, no mapped slots",
                }
            )
        )
    return pd.concat(rows, ignore_index=True)


def conditional_escape(r):
    """Conditional survival of a pre-fitted exposed grain over the measured flows.

    Sweep the entire dimensionless shear range. The denominator is length surveyed
    by the computation, never inferred area of rock or a predicted capture count.
    """
    e = r.exp
    tau = np.array([f.shear_pa for f in r.flows])
    weights = e.network.length_m / e.stations[-1]
    rows = []
    for mm in e.base.particles.diameters_mm:
        threshold = critical_shear(mm * 0.001, e.base.particles.density_kg_m3)
        for beta in np.arange(201) / 200:
            hazard = restart_rate(tau * beta / threshold) * 86400
            # The first interval begins after the anchor. Replays include
            # all days, including the abrupt low-flow return at their start.
            total = hazard[e.anchor + 1 :].sum(axis=0)
            for block in range(1, e.config.blocks + 1):
                rows.append(
                    {
                        "diameter_mm": mm,
                        "shear_fraction": beta,
                        "day": block * len(tau),
                        "zero_hazard_length_fraction": weights @ (total == 0),
                        "conditional_survival": weights @ np.exp(-total),
                    }
                )
                total += hazard.sum(axis=0)
    return pd.DataFrame(rows)


def interpolate_fields(table, days):
    """Sensitivity tables only. The primary run always uses the complete solver library."""
    q = np.array(sorted(table))
    if not np.array_equal(q, NODES):
        raise ValueError("Require all eleven preselected 2-D sensitivity flows")
    result = []
    for value in days.q_m3_s:
        if value in table:
            result.append(table[value])
            continue
        pos = np.searchsorted(q, value)
        if pos == 0 or pos == len(q):
            raise ValueError("No extrapolation of solver response")
        qa, qb = q[pos - 1 : pos + 1]
        lo, hi = table[qa], table[qb]
        f = (value - qa) / (qb - qa)

        def mix(name, f=f, lo=lo, hi=hi):
            return (1 - f) * getattr(lo, name) + f * getattr(hi, name)

        result.append(
            HydraulicField(
                mix("depth_m"),
                mix("velocity_m_s"),
                mix("discharge_m3_s"),
                mix("shear_pa"),
                mix("radius_m"),
                lo.direction,
            )
        )
    return result


def mixing_tables(e, folder):
    """Process grain shear thresholds before lateral averaging, an upper mixing limit."""
    with np.load(folder / "flow/cells.npz") as f:
        m = dict(f)
    tables = {}
    active = (m["s"] >= 0) & (m["s"] < m["length"])
    n = len(e.network.slope)
    profiles = []
    for i, q in enumerate(m["q"]):
        k = active & m["active"][i]
        r = m["r"][k]
        h = m["h"][i, k]
        a = m["unit"][r]
        speed = (a[:, 0] * m["hu"][i, k] + a[:, 1] * m["hv"][i, k]) / h
        table, mobility = flux_mixed_rates(
            e.base.particles, n, r, m["areas"][k], h, speed, m["tau"][i, k]
        )
        tables[q] = table
        for cls, mm in enumerate(e.base.particles.diameters_mm):
            profiles.append(
                pd.DataFrame(
                    {
                        "q_m3_s": q,
                        "diameter_mm": mm,
                        "reach": np.arange(n),
                        "mobile_forward_fraction": mobility[cls],
                        "effective_speed_m_s": table.speed[cls],
                        "mean_restart_rate_s": table.restart[cls],
                    }
                )
            )
    pd.concat(profiles, ignore_index=True).to_csv(folder / "flow/local_mobility.csv", index=False)
    return [tables[q] for q in e.days.q_m3_s]


def designs(e, flows, base):
    """One-factor-at-a-time experiments. Do not pool these as probabilities."""
    host = pd.read_csv(e.config.host_profile)
    cfg = e.config
    yield base, e, flows, None

    def change(**kwargs):
        return replace(e, bed=type(e.bed).model_validate(e.bed.model_dump() | kwargs))

    yield "no_exchange", change(exchange=False, open_fraction=0), flows, None
    yield "closed", change(open_fraction=0), flows, None
    yield "quarter_open", change(open_fraction=0.25), flows, None
    yield "stable_only", change(require_stable_gravel=True), flows, None
    yield "half_layer", change(layers=0.5), flows, None
    yield "two_layers", change(layers=2), flows, None
    yield "half_contact", change(contact_factor=0.5), flows, None
    yield "double_contact", change(contact_factor=2), flows, None
    for column in ("mineral_m", "mineral_2mm_m", "alternate_m", "bars_m"):
        yield column.removesuffix("_m"), change(host_d50_m=host[column].tolist()), flows, None
    yield "uniform", change(host_d50_m=host.host_d50_m.median()), flows, None
    yield "fixed_sites", e, flows, ()
    yield (
        "each_rise",
        e,
        flows,
        tuple(b * 35 + s for b in range(3) for s in (1, 16, 28) if b or s != 1),
    )
    yield "local_scour", replace(e, config=cfg.model_copy(update={"scour_span_m": 0})), flows, None
    yield (
        "short_release",
        replace(e, config=cfg.model_copy(update={"release_window_s": 300})),
        flows,
        None,
    )
    # Deliberate alternative, without inferring locations of natural gold delivery.
    particles = e.base.particles.model_copy(
        update={"source_reaches": list(range(len(e.network.start)))}
    )
    yield (
        "distributed",
        replace(e, base=e.base.model_copy(update={"particles": particles})),
        flows,
        None,
    )
    if base == "anuga":
        yield "mixing", e, flows, None
        smooth = window_stress(e.network, np.array([f.shear_pa for f in flows]), 45.0)
        yield "smooth", e, [replace(f, shear_pa=s) for f, s in zip(flows, smooth)], None
        yield "rectangular", e, hydraulics(e, solve), None
        table = import_fields(cfg.hydraulic_file, e.network, stress_column="area_shear_pa")
        yield "wet_area", e, [table[q] for q in e.days.q_m3_s], None
        primary = import_fields(cfg.hydraulic_file, e.network)
        yield "interpolated", e, interpolate_fields({q: primary[q] for q in NODES}, e.days), None
        for name in ("cut", "coarse", "fine"):
            table = import_fields(ROOT / f"hydro2d/{name}.csv", e.network)
            if set(table) != set(e.days.q_m3_s):
                raise ValueError(f"Rebuild the {name} flow archive for all days")
            yield name, e, [table[q] for q in e.days.q_m3_s], None
    yield "widening", e, hydraulics(e, widening), None
    for n in (0.035, 0.055):
        other = replace(e, network=replace(e.network, manning_n=np.full_like(e.network.slope, n)))
        yield f"rect_n{round(n * 1000):03d}", other, hydraulics(other, solve), None


def run_ensemble(experiment, flows, base, size, folder):
    cases = []
    panels = []
    seeds = range(experiment.base.project.random_seed, experiment.base.project.random_seed + size)
    for name, exp, water, refresh in designs(experiment, flows, base):
        tables = mixing_tables(exp, folder) if name == "mixing" else None
        for seed in seeds:
            run = replay(exp, flows=water, seed=seed, refresh_steps=refresh, rate_tables=tables)
            t = run.trace
            daily = run.daily()
            z = by_zone(run)
            coarse = t.particles.diameter_m == 0.003
            row = {
                "scenario": name,
                "seed": seed,
                "anchor_n": z.anchor_n.sum(),
                "mass_error_kg": daily.mass_error_kg.abs().max(),
                "r41_surface_3mm_first_crest": int(
                    (coarse & (t.states[2] == State.DEPOSITED) & (t.reach[2] == 41)).sum()
                ),
                "past_r41_3mm_d3": int((coarse & (t.reach[2] > 41)).sum()),
                "past_r41_3mm_d35": int((coarse & (t.reach[34] > 41)).sum()),
                "past_r41_3mm_d105": int((coarse & (t.reach[-1] > 41)).sum()),
                "surface_3mm_after_first_crest": int(
                    (
                        (t.states[2] == State.DEPOSITED)
                        & (t.particles.diameter_m == 0.003)
                        & (t.distance_m[2] > 0)
                    ).sum()
                ),
                "scour_capped_fraction": float(
                    (
                        run.shear / ((2650 - 1000) * 9.81 * np.asarray(exp.bed.host_d50_m)) > 0.1
                    ).mean()
                ),
            }
            for day in (28, 35, 70, 105):
                for item in ("persistent_n", "rest_n", "exited_n", "moving_n", "never_moved_n"):
                    row[f"{item[:-2]}_d{day}_n"] = int(daily[item].iloc[day - 1])
                if row[f"persistent_d{day}_n"] != z[f"same_d{day}_n"].sum():
                    raise ArithmeticError("Lost a persistent parcel in zonation")
            # Only a second transport episode counts. Remove the first pickup of
            # initially immobile material, even if it happened after the anchor.
            waiting = (t.states[exp.anchor] == State.DEPOSITED) & (t.distance_m[exp.anchor] == 0)
            picked_up = waiting & (t.distance_m[-1] > 0)
            row["remobilized_ids"] = int(
                ((t.remobilizations[-1] - t.remobilizations[exp.anchor]) > picked_up).sum()
            )
            cases.append(row)
            panels.append(
                z[["zone", "anchor_n", "same_d28_n", "same_d35_n", "same_d105_n"]].assign(
                    scenario=name, seed=seed
                )
            )
        print(
            name,
            "mean persistent parcels 35d / 105d",
            *(
                round(np.mean([r[f"persistent_d{d}_n"] for r in cases[-size:]]), 1)
                for d in (35, 105)
            ),
            flush=True,
        )
    trials = pd.DataFrame(cases)
    trials.to_csv(folder / "trials.csv", index=False)
    panels = pd.concat(panels, ignore_index=True)
    panels.to_csv(folder / "zone_trials.csv", index=False)
    compare = []
    for name, g in trials.groupby("scenario", sort=False):
        end = {
            "scenario": name,
            "seeds": len(g),
            "anchor_mean_n": g.anchor_n.mean(),
            "capped_fraction": g.scour_capped_fraction.mean(),
        }
        for d in (35, 105):
            keep = g[f"persistent_d{d}_n"]
            for stat, val in (("mean", keep.mean()), ("min", keep.min()), ("max", keep.max())):
                end[f"d{d}_{stat}_n"] = val
            end[f"d{d}_survival"] = (
                keep.sum() / g.anchor_n.sum() if g.anchor_n.sum() > 0 else np.nan
            )
        compare.append(end)
    pd.DataFrame(compare).to_csv(folder / "sensitivity.csv", index=False)
    scores = panels.groupby(["scenario", "zone"], as_index=False).agg(
        anchor_mean_n=("anchor_n", "mean"),
        mean_d35_n=("same_d35_n", "mean"),
        mean_d105_n=("same_d105_n", "mean"),
        min_d105_n=("same_d105_n", "min"),
        max_d105_n=("same_d105_n", "max"),
    )
    for d in (35, 105):
        y = f"mean_d{d}_n"
        scores[f"rank_d{d}"] = (
            scores.groupby("scenario")[y].rank(method="min", ascending=False).where(scores[y] > 0)
        )
    scores.to_csv(folder / "zone_sensitivity.csv", index=False)
    return scores


def report_ref(r, folder):
    if r.exp.anchor != 1 or len(r.exp.days) != 35 or len(r.trace.states) != 105:
        raise ValueError("These study summaries require the specified 1939 window x 3")
    if r.exp.bed.pockets:
        raise ValueError("No mapped channel slot geometry has been established in this study")
    r.write(folder)
    by_size(r).to_csv(folder / "sizes.csv", index=False)
    day_series(r).to_csv(folder / "zone_days.csv", index=False)
    rock_screen(r).to_csv(folder / "rock_screen.csv", index=False)
    conditional_escape(r).to_csv(folder / "conditional_slots.csv", index=False)
    zones = by_zone(r)
    zones.to_csv(folder / "zones.csv", index=False)
    t = r.trace
    pd.DataFrame(
        {
            "id": np.arange(len(t.release_s)),
            "diameter_mm": t.particles.diameter_m * 1000,
            "release_s": t.release_s,
            "mass_kg": t.particles.mass_kg,
            "before_reach": t.reach[1],
            "resting_before": t.resting(1),
            "same_day35": t.persisted(1, 34),
            "same_day70": t.persisted(1, 69),
            "same_day105": t.persisted(1, 104),
            "remobilizations_after_anchor": t.remobilizations[-1] - t.remobilizations[1],
            "cover_day35_m": t.cover_m[34],
            "cover_day105_m": t.cover_m[-1],
            "final_distance_m": t.distance_m[-1],
            "final_state": t.states[-1],
        }
    ).to_csv(folder / "parcels.csv", index=False)


def independent_event(e, folder):
    """A separate anti-gap control with only unflagged 1938 forcing and fresh inventories."""
    import datetime as dt

    cfg = e.config.model_copy(
        update={
            "blocks": 1,
            "hydraulic_file": None,
            "start_date": dt.date(1938, 5, 18),
            "anchor_date": dt.date(1938, 5, 19),
            "end_date": dt.date(1938, 6, 14),
        }
    )
    x = replace(e, config=cfg, days=read_days(cfg))
    if x.days.flag.ne("").any():
        raise ValueError("1938 control expected unflagged observations")
    replay(x).daily().to_csv(folder / "independent_1938_rectangular.csv", index=False)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path)
    parser.add_argument("--base", choices=("anuga", "rectangular"), default="anuga")
    parser.add_argument("--seeds", type=int, default=16)
    parser.add_argument("--reference-only", action="store_true")
    args = parser.parse_args()
    folder = args.output or (OUT / "rectangular" if args.base == "rectangular" else OUT)
    config = ROOT / ("rectangular.yaml" if args.base == "rectangular" else "cycles.yaml")
    e = load_experiment(config)
    flows = hydraulics(e)
    run = replay(e, flows=flows)
    report_ref(run, folder)
    independent_event(e, folder)
    sources = [
        config,
        ROOT / "wingdam.yaml",
        ROOT / "bed_profiles.csv",
        e.config.daily_file,
        ROOT / "bed_evidence/channel_samples.csv",
        ROOT / "derived/network.csv",
        ROOT / "derived/elevation.tif",
        ROOT / "derived/cross_sections.csv",
    ]
    if args.base == "anuga":
        sources.append(e.config.hydraulic_file)
        if not args.reference_only:
            sources.extend(ROOT / "hydro2d" / f"{case}.csv" for case in ("cut", "coarse", "fine"))
            if not (folder / "flow/cells.npz").is_file():
                raise ValueError("Generate or copy flow/cells.npz for subcell sensitivity tests")
    check = {str(x.relative_to(ROOT)): hashlib.sha256(x.read_bytes()).hexdigest() for x in sources}
    if args.base == "anuga" and not args.reference_only:
        check["output/flow/cells.npz"] = hashlib.sha256(
            (folder / "flow/cells.npz").read_bytes()
        ).hexdigest()
    (folder / "input_sha256.json").write_text(json.dumps(check, indent=2) + "\n")
    if args.reference_only:
        return
    if args.seeds < 2:
        raise ValueError("Use at least two seeds")
    table = run_ensemble(e, flows, args.base, args.seeds, folder)
    zones = by_zone(run).merge(
        table[table.scenario == args.base].drop(columns="scenario"), on="zone"
    )
    zones.to_csv(folder / "zones.csv", index=False)


if __name__ == "__main__":
    main()
