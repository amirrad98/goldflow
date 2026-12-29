"""Summarize matched-seed experiments while keeping amount and conditional retention separate."""

import argparse
from dataclasses import asdict

import numpy as np
import pandas as pd
from paired import CASES, DAYS, METHODS, OUT, SEEDS, ZONES, methods, scenario

from goldflow.cycles import renewal_steps

SUMMARY = OUT / "tables"


def aggregate(case, method):
    path = OUT / "runs" / case / method
    d = CASES[case]
    last = 28 if case.startswith("early") else 105
    trials = pd.read_csv(path / "zones_by_seed.csv")
    sizes = pd.read_csv(path / "sizes_by_zone.csv")
    ledger = pd.read_csv(path / "ledger.csv")
    if len(trials) != 20 * SEEDS or len(sizes) != 100 * SEEDS or len(ledger) != last * SEEDS:
        raise ValueError(f"Incomplete trial: {case} {method}")
    zone = trials.groupby("zone")
    summary = zone[["from_m", "to_m", "anchor_n", "anchor_covered_n", "held_covered_n"]].mean()
    end = f"same_d{last}_n"
    summary["held_n"] = zone[end].mean()
    summary["survival_pct"] = 100 * zone[end].sum() / zone.anchor_n.sum().replace(0, np.nan)
    summary["end_day"] = last
    summary["held_mass_kg"] = summary.held_n / 5000
    summary["held_min"] = zone[end].min()
    summary["held_max"] = zone[end].max()
    summary["held_sd"] = zone[end].std()
    summary["rank"] = summary.held_n.rank(method="min", ascending=False).where(summary.held_n > 0)
    if last == 105:
        summary["all_rest_d35_n"] = zone.rest_d35_n.mean()
        summary["held_from_d35_n"] = zone.spring_held_n.mean()
        summary["survival_from_d35_pct"] = (
            100 * zone.spring_held_n.sum() / zone.rest_d35_n.sum().replace(0, np.nan)
        )
    summary["total_rest_n"] = zone[f"rest_d{last}_n"].mean()
    summary["other_rest_n"] = summary.total_rest_n - summary.held_n
    periods = []
    for day in DAYS:
        if day > last:
            break
        col = "anchor_n" if day == 2 else f"same_d{day}_n"
        held = zone[col]
        rest = zone["anchor_n" if day == 2 else f"rest_d{day}_n"]
        counts = held.mean()
        row = pd.DataFrame(
            {
                "day": day,
                "eligible_n": zone.anchor_n.mean(),
                "held_n": counts,
                "rest_n": rest.mean(),
                "survival_pct": 100 * held.sum() / zone.anchor_n.sum().replace(0, np.nan),
                "rank": counts.rank(method="min", ascending=False).where(counts > 0),
                "held_min": held.min(),
                "held_max": held.max(),
                "held_sd": held.std(),
            }
        )
        periods.append(row)
    sort = sizes.groupby(["zone", "diameter_mm"])[["eligible", "held"]].mean()
    sort["survival_pct"] = 100 * sort.held / sort.eligible.replace(0, np.nan)
    # The ledger records event *increments*. A rest is a stop following motion.
    led = ledger.groupby("day")
    daily = led[
        [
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
        ]
    ].mean()
    daily["peak_residual_kg"] = led.mass_error_kg.apply(lambda x: x.abs().max())
    daily["unreleased_n"] = 5000 - daily[["rest_n", "moving_n", "exited_n", "never_moved_n"]].sum(
        axis=1
    )
    data = {"zones": summary, "checkpoints": pd.concat(periods), "diameters": sort, "daily": daily}
    return {
        k: v.reset_index().assign(case=case, method=method, year=d.year) for k, v in data.items()
    }


def paired(case, ref, method, day):
    def read(c):
        table = pd.read_csv(OUT / "runs" / c / method / "zones_by_seed.csv")
        return table.set_index(["zone", "seed"]).sort_index()

    a, b = read(case), read(ref)
    pd.testing.assert_index_equal(a.index, b.index)
    col = f"same_d{day}_n"
    diff = (a[col] - b[col]).groupby(level=0)
    mean = diff.mean()
    status = diff.agg(["min", "max", "std"])

    def pct(frame):
        pooled = frame.groupby(level=0).sum()
        return 100 * pooled[col] / pooled.anchor_n.replace(0, np.nan)

    status = status.rename(columns={k: "delta_" + k for k in status.columns})
    return status.assign(
        case=case,
        compared_to=ref,
        method=method,
        day=day,
        delta_held_n=mean,
        delta_eligible_n=(a.anchor_n - b.anchor_n).groupby(level=0).mean(),
        higher_seeds=(a[col] > b[col]).groupby(level=0).sum(),
        tied_seeds=(a[col] == b[col]).groupby(level=0).sum(),
        delta_survival_points=pct(a) - pct(b),
    ).reset_index()


def experiments(available):
    for case in CASES:
        for method in methods(case):
            if available and not (OUT / "runs" / case / method / "experiment.json").exists():
                continue
            yield case, method


def details(case):
    exp, path = scenario(case)
    cfg = exp.config
    days = exp.days
    template = CASES[case]
    assert cfg.refresh_between_blocks == template.renew
    assert exp.bed.require_stable_gravel == template.stable
    assert len(days) * cfg.blocks == (28 if case.startswith("early") else 105)
    return {
        "case": case,
        "routing": ", ".join(methods(case)),
        **asdict(template),
        "start": cfg.start_date,
        "end": cfg.end_date,
        "station": cfg.station,
        "days": len(days),
        "blocks": cfg.blocks,
        "flagged_per_block": (days.flag != "").sum(),
        "peak_m3_s": days.q_m3_s.max(),
        "peak_day": days.q_m3_s.argmax() + 1,
        "renewal_days": ", ".join(str(x + 1) for x in renewal_steps(exp)),
        "profile_file": cfg.host_profile.name,
        "hydraulic_file": cfg.hydraulic_file.name,
        "mesh_file": path.name,
        "viscosity_file": cfg.viscosity_file.name if cfg.viscosity_file else "",
    }


def main(available=False):
    if not available:
        SUMMARY.mkdir(parents=True, exist_ok=True)
    runs = list(experiments(available))
    blocks = [aggregate(c, m) for c, m in runs]
    tables = {k: pd.concat([p[k] for p in blocks], ignore_index=True) for k in blocks[0]}
    match = []
    for test, ref in [
        ("combined", "original"),
        ("terrain", "original"),
        ("point", "original"),
        ("combined", "point"),
        ("interpolate", "terrain"),
        ("mixture4", "interpolate"),
        ("mixture2", "mixture4"),
        ("combined", "mixture2"),
        ("mobile", "fines"),
        ("relief_spring", "relief"),
        ("early", "early_original"),
        *[
            (c, "combined")
            for c in CASES
            if c not in ("combined", "original", "early", "early_original", "point")
        ],
    ]:
        for method in METHODS:
            if (test, method) in runs and (ref, method) in runs:
                match.append(paired(test, ref, method, 28 if test == "early" else 105))
    for method in METHODS:
        if ("early", method) in runs and ("combined", method) in runs:
            match.append(paired("early", "combined", method, 28))
    if match:
        tables["differences"] = pd.concat(match, ignore_index=True)
    table = tables["zones"]
    tables["focus"] = table[table.zone.isin(ZONES)]
    tables["design"] = pd.DataFrame([details(k) for k in CASES])
    if not available:
        for k, table in tables.items():
            table.to_csv(SUMMARY / f"{k}.csv", index=False, float_format="%.12g")
    for c in ("original", "combined", "relief", "spring", "early", "aligned1938", "aligned1940"):
        print(
            tables["focus"]
            .query("case==@c")[["method", "zone", "anchor_n", "held_n", "survival_pct", "rank"]]
            .round(2)
            .assign(case=c)
            .to_string(index=False)
        )
    print(
        len(runs) * SEEDS, "replays. Maximum residual", tables["daily"].peak_residual_kg.max(), "kg"
    )
    return tables


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--available",
        action="store_true",
        help="Preview finished experiments without writing files",
    )
    main(p.parse_args().available)
