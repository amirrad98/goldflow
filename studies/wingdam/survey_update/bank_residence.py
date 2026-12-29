"""Compare simulated positions with independent 1996 high-water span statistics.

No clipping of paths or forced relation to flood stage. Positions near the nominal
edge are highly sensitive to registration. These are tests of relative placement.
"""

import numpy as np
import pandas as pd
import shapely as sh
from paired import HERE, OUT, ZONES
from sequence import CROSSED, directory
from sequence_check import residents
from terrain.catalog import route_and_zones

ROUTE, _ = route_and_zones()
BANKS = pd.read_csv(HERE / "banks/sections.csv")
MEMBERS = pd.read_csv(OUT / "sequence/identity.csv.gz")


def metrics(xy, z, shift):
    """Interpolate width and offset along the projected route. Hold nearest end value."""
    rows = BANKS[BANKS.zone == z].sort_values("station_m")
    points = xy + np.asarray(shift)
    station = sh.line_locate_point(ROUTE, sh.points(points))

    def interpolated(values):
        return np.interp(station, rows.station_m, values)

    def coordinates(s):
        return sh.get_coordinates(sh.line_interpolate_point(ROUTE, s))

    chord = coordinates(station + 15) - coordinates(station - 15)
    normal = np.stack([-chord[:, 1], chord[:, 0]], axis=1)
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    lateral = ((points - coordinates(station)) * normal).sum(axis=1)
    distance = np.abs(lateral - interpolated(rows.midpoint_offset_m))
    margin = interpolated(rows.bank_span_m / 2) - distance
    beyond = (station < rows.station_m.min()) | (station > rows.station_m.max())
    return margin, beyond


def outcomes(sample, zone):
    coords = sample[["x_m", "y_m"]].values
    margin, beyond = metrics(coords, zone, (0, 0))
    stats = {
        "pooled_n": len(coords),
        "inside_n": (margin >= 0).sum(),
        "inside_pct": (margin >= 0).mean() * 100,
        "within_2m_of_edge_n": (np.abs(margin) <= 2).sum(),
        "beyond_end_sections_n": beyond.sum(),
        "median_margin_m": np.median(margin),
    }
    for step in (5, 10):
        az = np.arange(8) * np.pi / 4
        offsets = np.c_[np.cos(az), np.sin(az)] * step
        overlap = np.stack([metrics(coords, zone, p)[0] >= 0 for p in offsets])
        values = 100 * overlap.mean(axis=1)
        stats[f"low_{step}m_pct"] = values.min()
        stats[f"high_{step}m_pct"] = values.max()
        stats[f"inside_all_{step}m_n"] = (overlap.all(axis=0) & (margin >= 0)).sum()
    return stats


def compare(treatments=CROSSED):
    for zone in ZONES:
        sample = MEMBERS[MEMBERS.zone == zone]
        # At the surveyed transect stations the centre offsets must reproduce
        # the rounded table values before evaluating off-line simulated positions.
        b = BANKS[BANKS.zone == zone]
        margin, _ = metrics(b[["x_m", "y_m"]].values, zone, (0, 0))
        np.testing.assert_allclose(
            margin, b.bank_span_m / 2 - abs(b.midpoint_offset_m), rtol=0, atol=1e-6
        )
        for tag in ["chronological", "in_all_five"]:
            yield dict(zone=zone, cohort=tag, **outcomes(sample[sample[tag]], zone))
        for name in treatments:
            scene = residents(directory("chronological", "linear", name))
            scene = scene[(scene.zone == zone) & scene.held_d105]
            yield dict(zone=zone, cohort=name, **outcomes(scene, zone))


if __name__ == "__main__":
    result = pd.DataFrame(compare())
    for z in ZONES:
        x = result[result.zone == z].set_index("cohort")
        np.testing.assert_allclose(x.loc["terrain_combined"], x.loc["chronological"])
    result = result[~result.cohort.eq("chronological")].reset_index(drop=True)
    result.to_csv(OUT / "observations/bank_residence.csv", index=False, float_format="%.11g")
    print(result.round(2).to_string(index=False))
