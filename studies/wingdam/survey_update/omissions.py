"""Measure how strongly individual observations and their coordinates constrain the inputs."""

from pathlib import Path

import numpy as np
import pandas as pd
from gravel.cards import scenario

HERE = Path(__file__).resolve().parent
G = HERE / "gravel"


def build():
    net = pd.read_csv(HERE.parent / "derived/network.csv")
    aris = pd.read_csv(G / "observations.csv")
    card = pd.read_csv(G / "cards.csv").set_index("site").loc[5]
    point = (
        pd.read_csv(G / "placements.csv").query("site==5 and placement=='card'").station_m.item()
    )
    masks = {f"omit_{s}": aris[aris.sample_id != s] for s in aris.sample_id}
    masks["both_ends"] = aris[~aris.sample_id.isin([59506, 59507])]
    other = aris[aris.alternate_inside_width].copy()
    other["station_m"] = other.alternate_station_m
    masks["geo"] = other
    base = pd.read_csv(G / "site5_card.csv")
    rows = []
    for key, inputs in masks.items():
        series = scenario(net, inputs, card, point)
        changed = np.abs(series.host_d50_m - base.host_d50_m) > 1e-12
        if key in {"omit_59503", "geo"}:
            series["evidence"] = f"ARIS 40787 and CA964 Site 5, assumed 2 mm limit | {key}"
            series.to_csv(G / f"{key}.csv", index=False, float_format="%.15g")
        if key in {"both_ends", "omit_59506", "omit_59507"}:
            np.testing.assert_allclose(
                base[["host_d50_m", "coarse_pebble", "coarse_cobble"]],
                series[["host_d50_m", "coarse_pebble", "coarse_cobble"]],
                rtol=0,
                atol=1e-13,
            )
        for zone in (8, 18):
            a, b = net.length_m.sum() * np.array([zone - 1, zone]) / 20
            length = np.maximum(
                0, np.minimum(net.station_end_m, b) - np.maximum(net.station_start_m, a)
            )
            np.testing.assert_allclose(length.sum(), b - a)
            rows.append(
                {
                    "test": key,
                    "zone": zone,
                    "sites": len(inputs) + 1,
                    "reaches_affected_on_route": changed.sum(),
                    "zone_changed_m": length[changed].sum(),
                    "zone_extended_m": length[series.extended].sum(),
                    "mean_host_proxy_mm": 1000 * np.average(series.host_d50_m, weights=length),
                    "reference_mm": 1000 * np.average(base.host_d50_m, weights=length),
                    "mean_cobble_share": np.average(series.coarse_cobble, weights=length),
                }
            )
    pd.DataFrame(rows).to_csv(G / "withholding.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    build()
