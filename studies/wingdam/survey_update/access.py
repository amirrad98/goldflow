"""Sensitivity to an unknown limit on gravel-pore entry, independent of the sediment mix.

Nixon (1941) described possible silt sealing at the creek scale. A leakage description
cannot give the probability that a gold grain enters a pore. These are bounding tests.
"""

import argparse

import numpy as np
import pandas as pd
import rasterio
from crossed import parts, summarize
from paired import SEEDS, STUDY, ZONES
from sequence import ACCESS, ACCESS_STEPS, BEDS, CROSSED, directory
from sequence_check import residents, scores, verify
from stability import N_RESAMPLES, cluster_intervals


def locations():
    """Combine six bed treatments with six partial-access tests, each with a defined share."""
    cases = {name: directory("chronological", "linear", name) for name in CROSSED}
    for surface in BEDS:
        args = ("chronological", "linear", surface + "_combined")
        for pct in ACCESS_STEPS:
            path = directory(*args, pct)
            if pct == 0:
                # No spatial distribution can be normalized when nobody stays.
                closed = pd.read_csv(path / "zones_by_seed.csv")
                assert not closed[closed.zone.isin(ZONES)].same_d105_n.any()
            else:
                cases[f"{surface}_{pct}"] = path
    cohorts = {k: residents(path) for k, path in cases.items()}
    assert len(cohorts) == 12
    with rasterio.open(STUDY / "derived/elevation.tif") as ds:
        assert ds.crs.to_epsg() == 3157
        origin = np.array([ds.bounds.left, ds.bounds.bottom])
    cells, shifts = summarize(cohorts, origin)
    quarters, halves = parts(cohorts)
    for key, table in [
        ("cells", cells),
        ("shifts", shifts),
        ("halves", halves),
        ("quarters", quarters),
    ]:
        table.to_csv(ACCESS / (key + ".csv"), index=False, float_format="%.12g")


def analyze(beds=BEDS, write=True):
    rng = np.random.default_rng(8701)
    weights = rng.multinomial(SEEDS, np.full(SEEDS, 1 / SEEDS), size=N_RESAMPLES)
    audits, tables, differences = [], [], []
    for surface in beds:
        treatment = surface + "_combined"
        args = ("chronological", "linear", treatment)
        base = directory(*args)
        for pct in (*ACCESS_STEPS, 100):
            fraction = None if pct == 100 else pct
            path = directory(*args, fraction)
            print("Checking", path.name, flush=True)
            if pct != 100:
                audit = verify(*args, fraction)
                audits.append(dict(audit, surface=surface, access_pct=pct))
                for name in ("schedule.csv", "hydraulics.csv", "flux_projection.csv"):
                    if (base / name).read_bytes() != (path / name).read_bytes():
                        raise ValueError(f"Water conditions changed in {path.name}")
            tab = scores(path, args[0], args[1]).drop(columns=["order", "method"])
            samples = pd.read_csv(path / "zones_by_seed.csv")
            log = pd.read_csv(path / "ledger.csv")
            end = log.query("day==105")
            assert len(end) == SEEDS
            assert end.persistent_n.mean() == tab.day105.sum()
            np.testing.assert_array_equal(
                samples.groupby("zone").same_d105_n.sum().to_numpy(), SEEDS * tab.day105
            )
            tab["exit_pct"] = 100 * end.exited_n.mean() / 5000
            tab["entries_per_release"] = log.entries.sum() / SEEDS
            tab["access_pct"] = pct
            tab["surface"] = surface
            tables.append(tab)
            diff = pd.DataFrame(cluster_intervals(samples, weights))
            differences.append(diff.assign(surface=surface, access_pct=pct))
    result = pd.concat(tables, ignore_index=True)
    print(
        result.loc[
            result.zone.isin(ZONES),
            ["surface", "access_pct", "zone", "day2", "day105", "held_pct", "exit_pct"],
        ]
        .round(2)
        .to_string(index=False)
    )
    if write:
        assert tuple(beds) == BEDS
        locations()
        for name, data in [
            ("verified", pd.DataFrame(audits)),
            ("summary", result),
            ("differences", pd.concat(differences, ignore_index=True)),
        ]:
            data.to_csv(ACCESS / (name + ".csv"), index=False, float_format="%.12g")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check-surface", choices=BEDS, help="Check one surface without exporting")
    args = p.parse_args()
    if args.check_surface:
        analyze([args.check_surface], write=False)
    else:
        analyze()
