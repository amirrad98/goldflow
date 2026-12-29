"""Remove each field observation in turn. Hold the release, discharge and terrain fixed."""

import sys
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from goldflow.cycles import hydraulics, load_experiment, replay

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from hydro2d.routes import OUT, trajectories
from scripts.bed_profile import medians
from scripts.floods import by_zone


def profiles(exp):
    """Apply the same size bins, interpolation, end extension and precision as bed_profile."""
    survey = pd.read_csv(ROOT / "bed_evidence/channel_samples.csv").sort_values("station_m")
    x = exp.network.length_m
    position = x.cumsum() - x / 2
    coarse = medians(survey)[0]
    reference = np.array(exp.bed.host_d50_m)
    for site in survey.itertuples():
        keep = survey.sample_id != site.sample_id
        estimates = np.exp(
            np.interp(np.r_[position, site.station_m], survey.station_m[keep], np.log(coarse[keep]))
        )
        d = np.array([float(f"{v:.12g}") for v in estimates[:-1]])
        delta = (d - reference) * 1000
        diagnostic = {
            "omitted": site.sample_id,
            "station_m": site.station_m,
            "reported_classes_proxy_mm": 1000 * coarse[~keep][0],
            "other_sites_proxy_mm": 1000 * estimates[-1],
            "changed_reaches": np.count_nonzero(delta),
            "max_change_mm": abs(delta).max(),
        }
        yield diagnostic, d


def collect(folder=OUT):
    e = load_experiment(ROOT / "cycles.yaml")
    surfaces = hydraulics(e)
    diagnostics = []
    arms = []
    columns = ["seed", "zone", "anchor_n", "same_d35_n", "same_d105_n"]
    # No perturbation is necessary when removing a redundant interpolation point.
    for item, values in profiles(e):
        diagnostics.append(item)
        if not item["changed_reaches"]:
            continue
        bed = e.bed.model_copy(update={"host_d50_m": tuple(values)})
        trial = replace(e, bed=bed)
        with TemporaryDirectory() as tmp:
            for seed, _, path in trajectories(trial, folder / "flow/cells.npz", Path(tmp), 16):
                reach = replay(trial, flows=surfaces, seed=seed)
                np.testing.assert_array_equal(path.trace.release_s, reach.trace.release_s)
                for method, r in (("paths", path), ("anuga", reach)):
                    d = r.daily()
                    z = by_zone(r).assign(seed=seed)[columns]
                    np.testing.assert_array_equal(
                        z[["anchor_n", "same_d35_n", "same_d105_n"]].sum(),
                        d.persistent_n.iloc[[1, 34, 104]],
                    )
                    err = d.mass_error_kg.abs().max()
                    if err > 1e-10:
                        raise ArithmeticError("Failed parcel mass closure")
                    arms.append(
                        z.assign(routing=method, omitted=item["omitted"], mass_error_kg=err)
                    )
                print(item["omitted"], seed, flush=True)
    effects = pd.DataFrame(diagnostics)
    effects.to_csv(folder / "site_profiles.csv", index=False)
    trials = pd.concat(arms, ignore_index=True)
    trials.to_csv(folder / "site_trials.csv", index=False)
    summary(folder)


def summary(folder):
    effects = pd.read_csv(folder / "site_profiles.csv")
    trials = pd.read_csv(folder / "site_trials.csv")
    main = pd.read_csv(folder / "zone_trials.csv")
    ref = main[main.scenario == "anuga"].assign(routing="anuga")
    direct = pd.read_csv(folder / "paths/zone_trials.csv").assign(routing="paths")
    columns = ["seed", "zone", "anchor_n", "same_d35_n", "same_d105_n", "routing"]
    baseline = pd.concat([ref[columns], direct[columns]], ignore_index=True)
    frames = [baseline.assign(omitted=0, reused=True)]
    for item in effects.itertuples():
        subset = trials[trials.omitted == item.omitted] if item.changed_reaches else baseline
        frames.append(subset.assign(omitted=item.omitted, reused=not item.changed_reaches))
    records = pd.concat(frames, ignore_index=True)
    keys = ["omitted", "routing", "zone"]
    if len(records) != 7 * 2 * 16 * 20 or records.duplicated([*keys, "seed"]).any():
        raise ValueError("Incomplete site influence tests")
    result = records.groupby(keys, as_index=False).agg(
        reused=("reused", "first"),
        mean_available=("anchor_n", "mean"),
        mean_day35=("same_d35_n", "mean"),
        mean_day105=("same_d105_n", "mean"),
        min_day105=("same_d105_n", "min"),
        max_day105=("same_d105_n", "max"),
    )
    result["survival"] = result.mean_day105 / result.mean_available.replace(0, np.nan)
    result["rank_count"] = (
        result.groupby(["omitted", "routing"])
        .mean_day105.rank(method="min", ascending=False)
        .where(result.mean_day105 > 0)
    )
    result.to_csv(folder / "site_influence.csv", index=False)
    print(
        result[(result.zone == 8) & ((~result.reused) | (result.omitted == 0))].to_string(
            index=False
        )
    )


if __name__ == "__main__":
    collect()
