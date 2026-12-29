"""Sensitivity to replacing WSC estimates with adjacent unflagged flows, offline."""

import argparse
from dataclasses import replace
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from goldflow.cycles import hydraulics, load_experiment, replay
from goldflow.mesh_cycles import trajectories

if __package__:
    from .floods import OUT, ROOT, by_zone
else:
    from floods import OUT, ROOT, by_zone

from flood_evidence.check import verify

CASES = ("published", "previous", "following")
METHODS = ("anuga", "paths")
SEEDS = range(42026, 42042)
NAMES = ["anchor_n", "same_d35_n", "same_d105_n"]
SNAPSHOT = ("states", "reach", "offset_m", "distance_m", "cover_m", "remobilizations")


def forcing(exp):
    """Preserve the published data alongside each substitute and its source date."""
    src = verify()
    days = exp.days
    original = src.loc[
        src.date.between(pd.Timestamp(exp.config.start_date), pd.Timestamp(exp.config.end_date))
    ]
    pd.testing.assert_frame_equal(days, original.reset_index(drop=True), check_exact=True)
    np.testing.assert_equal([len(days), exp.anchor, exp.config.blocks], [35, 1, 3])
    flags = days.flag.eq("Estimated")
    np.testing.assert_array_equal(np.flatnonzero(flags) + 1, [4, 5, 6, 9, 14, 31])
    table = days.rename(columns={"q_m3_s": "published_m3_s"}).copy()
    for case, fill in [("previous", "ffill"), ("following", "bfill")]:
        dates = getattr(days.date.mask(flags), fill)()
        q = dates.map(days.set_index("date").q_m3_s)
        if q.isna().any() or dates.isin(days.date[flags]).any():
            raise ValueError("Substitution must use an adjacent unflagged day within this window")
        np.testing.assert_array_equal(q[~flags], days.q_m3_s[~flags])
        np.testing.assert_array_equal(np.flatnonzero(q.ne(days.q_m3_s)) + 1, [4, 5, 6, 9, 31])
        clean_dates = days.date[~flags]
        for day, donor in zip(days.date[flags], dates[flags], strict=True):
            expected = (
                clean_dates[clean_dates < day].max()
                if case == "previous"
                else clean_dates[clean_dates > day].min()
            )
            if donor != expected:
                raise ValueError(f"Wrong {case} donor for {day.date()}")
        table[case + "_date"] = dates
        table[case + "_m3_s"] = q
    return table


def signature(values):
    """Fingerprint all IDs in order over the common days, before the first estimate."""
    h = sha256()
    for key in ("release_s", "diameter_m", "mass_kg", *SNAPSHOT, "xy", "cell"):
        if key in values:
            raw = values[key] if key in ("release_s", "diameter_m", "mass_kg") else values[key][:3]
            h.update(np.ascontiguousarray(raw).tobytes())
    return h.hexdigest()


def collect(exp, table):
    panels = []
    for case in CASES:
        trial = replace(exp, days=exp.days.assign(q_m3_s=table[case + "_m3_s"]))
        fields = hydraulics(trial)
        with TemporaryDirectory() as tmp:
            iterator = trajectories(
                trial, OUT / "flow/cells.npz", Path(tmp), len(SEEDS), subset=True
            )
            for seed, planar, path in iterator:
                reach = replay(trial, flows=fields, seed=seed)
                np.testing.assert_array_equal(path.trace.release_s, reach.trace.release_s)
                np.testing.assert_array_equal(
                    path.trace.particles.diameter_m, reach.trace.particles.diameter_m
                )
                for method, run in zip(METHODS, (reach, path), strict=True):
                    t = run.trace
                    daily = run.daily()
                    np.testing.assert_allclose(t.particles.mass_kg.sum(), 1.0, rtol=0, atol=1e-12)
                    np.testing.assert_array_equal(daily.q_m3_s, np.tile(trial.days.q_m3_s, 3))
                    np.testing.assert_array_equal(daily.flag, np.tile(exp.days.flag, 3))
                    result = by_zone(run, days=(2, 35, 105))[["zone", *NAMES]]
                    np.testing.assert_array_equal(
                        result[NAMES].sum(), daily.persistent_n.iloc[[1, 34, 104]]
                    )
                    values = dict(
                        vars(t), diameter_m=t.particles.diameter_m, mass_kg=t.particles.mass_kg
                    )
                    if method == "paths":
                        values.update(xy=planar.xy, cell=planar.cell)
                    panels.append(
                        result.assign(
                            scenario=case,
                            routing=method,
                            seed=seed,
                            days1_3_sha256=signature(values),
                            max_mass_error_kg=daily.mass_error_kg.abs().max(),
                        )
                    )
                print(case, seed, flush=True)
    return pd.concat(panels, ignore_index=True)


def check(trials):
    keys = ["scenario", "routing", "seed", "zone"]
    ix = pd.MultiIndex.from_product([CASES, METHODS, SEEDS, range(1, 21)], names=keys)
    pd.testing.assert_index_equal(trials.set_index(keys).sort_index().index, ix.sort_values())
    for col in NAMES:
        if not pd.api.types.is_integer_dtype(trials[col]):
            raise ValueError("Inventory must be integer")
    if not (
        trials.anchor_n.ge(trials.same_d35_n)
        & trials.same_d35_n.ge(trials.same_d105_n)
        & trials.same_d105_n.ge(0)
    ).all():
        raise ValueError("Continuous residence cannot increase")
    if not trials.max_mass_error_kg.between(0, 1e-10).all():
        raise ValueError("Failed mass balance")
    paired = trials.groupby(["routing", "seed"])
    if not trials.days1_3_sha256.str.fullmatch("[0-9a-f]{64}", na=False).all():
        raise ValueError("Invalid day 1–3 signature")
    np.testing.assert_array_equal(paired.days1_3_sha256.nunique(), 1)
    np.testing.assert_array_equal(trials.groupby("routing").days1_3_sha256.nunique(), len(SEEDS))
    np.testing.assert_array_equal(trials.groupby(keys[:-1]).max_mass_error_kg.nunique(), 1)
    if not trials.groupby(keys[:-1]).anchor_n.sum().between(1, 5000).all():
        raise ValueError("Invalid reference cohort size")
    np.testing.assert_array_equal(trials.groupby(["routing", "seed", "zone"]).anchor_n.nunique(), 1)
    for method, folder in zip(METHODS, (OUT, OUT / "paths"), strict=True):
        original = pd.read_csv(folder / "zone_trials.csv")
        if method == "anuga":
            original = original.query("scenario == 'anuga'")
        reference = trials.query("scenario == 'published' and routing == @method")
        cols = ["seed", "zone", *NAMES]
        pd.testing.assert_frame_equal(
            reference[cols].sort_values(cols, ignore_index=True),
            original[cols].sort_values(cols, ignore_index=True),
            check_exact=True,
        )
        with np.load(folder / "trajectories.npz") as saved:
            np.testing.assert_equal(
                signature(saved),
                reference.loc[reference.seed.eq(SEEDS[0]), "days1_3_sha256"].iat[0],
            )


def summarize(trials, zones):
    by = ["scenario", "routing"]
    if zones:
        by.append("zone")
    else:
        trials = trials.groupby([*by, "seed"], as_index=False)[NAMES].sum()
    groups = trials.groupby(by)
    result = groups.anchor_n.agg(mean_anchor="mean", seeds="size")
    for day in (35, 105):
        prefix = f"d{day}"
        means = groups[f"same_d{day}_n"].mean()
        result[prefix + "_mean"] = means
        result[prefix + "_survival"] = means / result.mean_anchor.replace(0, np.nan)
        if zones:
            result[prefix + "_rank"] = (
                means.groupby(level=[0, 1]).rank(ascending=False, method="min").where(means.gt(0))
            )
    return result.reset_index()


def run(check_only=False):
    exp = load_experiment(ROOT / "cycles.yaml")
    table = forcing(exp)
    data = OUT / "gauge_trials.csv"
    if check_only:
        trials = pd.read_csv(data, converters={"max_mass_error_kg": float})
    else:
        trials = collect(exp, table)
    check(trials)
    results = {
        "forcing": table,
        "trials": trials,
        "totals": summarize(trials, False),
        "zones": summarize(trials, True),
    }
    for label, frame in results.items():
        out = OUT / f"gauge_{label}.csv"
        if not check_only:
            frame.to_csv(out, index=False)
        dates = ["date", "previous_date", "following_date"] if label == "forcing" else None
        saved = pd.read_csv(
            out,
            parse_dates=dates,
            keep_default_na=label != "forcing",
            converters=dict.fromkeys(frame.select_dtypes("floating"), float),
        )
        pd.testing.assert_frame_equal(frame, saved, check_dtype=False, check_exact=True)
    print(results["totals"].to_string(index=False))
    print(results["zones"].query("zone in (5,8,18)").to_string(index=False))
    print("Max mass residual", trials.max_mass_error_kg.max())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--check", action="store_true", help="Check saved results without rerunning transport"
    )
    run(p.parse_args().check)
