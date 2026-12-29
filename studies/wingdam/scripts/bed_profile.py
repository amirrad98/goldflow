"""Make grain-size scenarios from reported local size classes. No assay input."""

from pathlib import Path

import numpy as np
import pandas as pd

STUDY = Path(__file__).resolve().parents[1]


def medians(sites, pebble_min_mm=4.0):
    """Interpolate in log size within reported bins, returning metres."""
    p, c = sites.pebble_pct, sites.cobble_pct
    f = sites.sand_pct + sites.silt_clay_pct
    if (
        not np.allclose(p + c + f + sites.organics_pct, 100)
        or (p <= 0).any()
        or (c <= 0).any()
        or (f >= p + c).any()
        or min(
            p.min(),
            c.min(),
            sites.sand_pct.min(),
            sites.silt_clay_pct.min(),
            sites.organics_pct.min(),
        )
        < 0
    ):
        raise ValueError("Expected complete grain bins with median coarser than sand")

    def interp(fines):
        target = (p + c + fines) / 2 - fines
        return (
            np.where(
                target <= p,
                pebble_min_mm * (64 / pebble_min_mm) ** (target / p),
                64 * 4 ** ((target - p) / c),
            )
            / 1000
        )

    return interp(0), interp(f)


def profile():
    df = pd.read_csv(STUDY / "derived/network.csv")
    sites = pd.read_csv(STUDY / "bed_evidence/channel_samples.csv").sort_values("station_m")
    if not (
        len(sites) == 6
        and sites.inside_width.all()
        and sites.bedrock_exposed.eq("No").all()
        and sites.stream_class.eq("Primary").all()
    ):
        raise ValueError("Review changed field observations before extrapolating the texture")
    centre = df.length_m.cumsum() - df.length_m / 2

    def along(s, d):
        return np.exp(np.interp(centre, s.station_m, np.log(d)))

    coarse, mineral = medians(sites)
    alt = sites[sites.alternate_inside_width].copy()
    alt["station_m"] = alt.alternate_station_m
    bars = sites[sites.site_type == "Longitudinal_Bar"]
    host = along(sites, coarse)
    left = np.clip(np.searchsorted(sites.station_m, centre) - 1, 0, len(sites) - 1)
    right = np.clip(np.searchsorted(sites.station_m, centre), 0, len(sites) - 1)
    row = pd.DataFrame(
        {
            "reach": df.reach,
            "centre_m": centre,
            "left_site": sites.sample_id.to_numpy()[left],
            "right_site": sites.sample_id.to_numpy()[right],
            "extended": left == right,
            "host_d50_m": host,
            "mineral_m": along(sites, mineral),
            "mineral_2mm_m": along(sites, medians(sites, 2)[1]),
            "alternate_m": along(alt, medians(alt)[0]),
            "bars_m": along(bars, medians(bars)[0]),
            "evidence": "ARIS 40787 | coarse class log median proxy | no observed surface D50",
        }
    )
    return row


if __name__ == "__main__":
    profile().to_csv(STUDY / "bed_profiles.csv", index=False, float_format="%.12g")
