"""Additional 35-day gauge windows, independent releases and no gap bridging."""

import argparse
from dataclasses import replace

import numpy as np
import pandas as pd
from water_fields import CACHE, HERE, OUT, STUDY, collect, key, run

from goldflow.cycles import load_experiment, read_days

ALIGNED = (1938, 1940)


def aligned(year):
    """Match all available seasonal peaks to day 20 of the reference experiment."""
    exp = load_experiment(HERE / "replay.yaml")
    all_days = pd.read_csv(exp.config.daily_file, parse_dates=["date"], keep_default_na=False)
    year_days = all_days[(all_days.station == exp.config.station) & (all_days.date.dt.year == year)]
    if year_days.empty or year_days.q_m3_s.eq(year_days.q_m3_s.max()).sum() != 1:
        raise ValueError("Expected a unique highest available daily discharge")
    peak = year_days.loc[year_days.q_m3_s.idxmax(), "date"]
    start = peak - pd.Timedelta(days=19)
    tag = "fields" if year == 1939 else f"aligned{year}"
    cfg = exp.config.model_copy(
        update={
            "start_date": start.date(),
            "end_date": (peak + pd.Timedelta(days=15)).date(),
            "anchor_date": (start + pd.Timedelta(days=1)).date(),
            "hydraulic_file": OUT / "flow" / (tag + ".csv"),
        }
    )
    days = read_days(cfg)
    if len(days) != 35 or days.q_m3_s.argmax() != 19:
        raise ValueError("Window is not peak-aligned")
    if year == 1939:
        pd.testing.assert_frame_equal(days, exp.days)
        assert cfg == exp.config
    return replace(exp, config=cfg, days=days)


def field_experiment(year, relief=False):
    """Only the profile geometry changes. The original 1939 profile archive is reused."""
    a = aligned(year)
    if not relief:
        return a
    name = "relief" if year == 1939 else f"relief{year}"
    config = a.config.model_copy(update={"hydraulic_file": OUT / f"flow/{name}.csv"})
    return replace(a, config=config)


def additional(relief=False):
    """Only solve discharges outside both of the previously selected periods."""
    common = set(aligned(1939).days.q_m3_s)
    if not relief:
        common.update(load_experiment(STUDY / "control1938.yaml").days.q_m3_s)
    extra = set().union(*(aligned(y).days.q_m3_s for y in ALIGNED)) - common
    if len({key(q) for q in common | extra}) != len(common | extra):
        raise ValueError("Cache keys are ambiguous at 0.01 m³/s")
    return sorted(extra)


def solve(threads, part, parts, relief=False):
    cache = CACHE / "relief" if relief else CACHE
    if parts < 1 or not 0 <= part < parts or threads < 1:
        raise ValueError("Invalid worker partition")
    with np.load(cache / "mesh.npz") as f:
        mesh = dict(f)
    exp = field_experiment(1940, relief)
    for q in additional(relief)[part::parts]:
        path = cache / key(q)
        if path.with_suffix(".npz").exists() and path.with_suffix(".csv").exists():
            with np.load(path.with_suffix(".npz")) as data:
                if data["q"] != q or data["cut"] != 0:
                    raise ValueError("Wrong cached flow")
                np.testing.assert_allclose(data["z"], mesh["z"], atol=1e-10, rtol=0)
            continue
        print("Starting", path.name, flush=True)
        run(mesh, exp, float(q), 0, "DE1", threads, 10800, 120, path, check=True)


def export(relief=False):
    cache = CACHE / "relief" if relief else CACHE
    with np.load(cache / "mesh.npz") as mesh:
        for y in ALIGNED:
            exp = field_experiment(y, relief)
            for q in set(exp.days.q_m3_s):
                with np.load(cache / (key(q) + ".npz")) as data:
                    np.testing.assert_allclose(data["z"], mesh["z"], atol=1e-10, rtol=0)
            table, audit = collect(
                cache, exp, exp.days.q_m3_s, OUT / "flow", exp.config.hydraulic_file.stem
            )
            table.to_csv(
                exp.config.hydraulic_file, index=False, float_format="%.12g", lineterminator="\n"
            )
            print(y, len(audit), "solutions, maximum outlet error %", audit.max_q_error_pct.max())
    if relief:
        return
    frames = [aligned(y).days.assign(window=y, day=np.arange(1, 36)) for y in [1938, 1939, 1940]]
    pd.concat(frames).to_csv(OUT / "flow/aligned_gauge.csv", index=False)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("command", choices=("solve", "export"))
    p.add_argument("--part", type=int, default=0)
    p.add_argument("--parts", type=int, default=1)
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--relief", action="store_true")
    a = p.parse_args()
    if a.command == "solve":
        solve(a.threads, a.part, a.parts, a.relief)
    else:
        export(a.relief)
