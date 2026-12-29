"""Transfer only relative channel *shape* from geological sections as a sensitivity."""

import numpy as np
import pandas as pd
import rasterio
from rasterio.features import rasterize
from scipy.integrate import trapezoid
from shapely import LineString, distance, line_locate_point, points
from water_fields import CACHE, HERE, STUDY

from goldflow.terrain.footprint import triangle_means

TARGET = CACHE / "relief"
DATA = STUDY / "derived"
SHAPE = HERE / "terrain"


def profiles():
    sections = (
        pd.read_csv(HERE / "water/historical_sections.csv").set_index("section").loc[["G", "I"]]
    )
    points = pd.read_csv(HERE / "water/historical_picks.csv")
    assert (
        sections[["field_depth_m", "observed_stage_m", "modern_bed_elevation_m"]].isna().all().all()
    )
    picks = {}
    for key, s in sections.iterrows():
        d = points[points.section == key]
        horizontal = d.along_section_m.to_numpy()
        np.testing.assert_allclose(horizontal[-1], s.along_section_span_m)
        y = d.graphic_thickness_m.to_numpy()
        np.testing.assert_allclose(y.max(), s.drawn_blue_height_m)
        assert np.all(y >= 0) and y[0] == y[-1] == 0 and np.all(np.diff(horizontal) > 0)
        picks[key] = (horizontal / horizontal[-1], y)
    return sections, picks


def check_drawings():
    sections, picks = profiles()
    x = sections.station_m.to_numpy()
    n = pd.read_csv(DATA / "network.csv")
    assert n.manning_n.nunique() == 1
    rough = n.manning_n.iloc[0]
    z = np.interp(x, n.station_start_m, n.smoothed_z0_m)
    length = x[1] - x[0]
    slope = (
        sections.loc["G", "drawn_waterline_local_m"] - sections.loc["I", "drawn_waterline_local_m"]
    ) / length
    data = []
    for key, s in sections.iterrows():
        position, h = picks[key]
        # Compare the literal drawings and one pen-width perturbation in each direction.
        # Scaling the whole shape preserves the traced banks.
        for width in ["across_stream_span_m", "across_stream_alternate_secant_m"]:
            xs = position * s[width]
            for factor in (-1, 0, 1):
                y = h * (1 + factor * s.paired_height_half_range_m / h.max())
                a = trapezoid(y, xs)
                perimeter = np.hypot(np.diff(xs), np.diff(y)).sum()
                r = a / perimeter
                data.append(
                    {
                        "section": key,
                        "station_m": s.station_m,
                        "width_method": width,
                        "stroke_shift": factor,
                        "span_m": xs[-1],
                        "graphic_height_m": y.max(),
                        "graphic_area_m2": a,
                        "radius_m": r,
                        "roughness": rough,
                        "graphic_slope": slope,
                        "low_profile_slope": (z[0] - z[1]) / length,
                        "implied_normal_q_m3_s": a * r ** (2 / 3) * np.sqrt(slope) / rough,
                    }
                )
    d = pd.DataFrame(data)
    d.to_csv(SHAPE / "drawing_check.csv", index=False, float_format="%.11g")
    print(d.loc[d.stroke_shift == 0, ["section", "span_m", "implied_normal_q_m3_s"]])


def shape_weight(u, x, y):
    """Fold two banks to avoid assuming a preserved thalweg or historical bank orientation."""
    v = 0.5 * (np.interp(0.5 * (1 + u), x, y, right=0) + np.interp(0.5 * (1 - u), x, y, left=0))
    support = np.abs(2 * x - 1)
    grid = np.r_[0, support]
    scale = 0.5 * (np.interp(0.5 * (1 + grid), x, y) + np.interp(0.5 * (1 - grid), x, y))
    return v / scale.max()


def depression(station, offset):
    """A field-sized test of missing relief, never an absolute historical stage."""
    section, picks = profiles()
    card = pd.read_csv(HERE / "gravel/cards.csv").set_index("site").loc[5]
    s5 = (
        pd.read_csv(HERE / "gravel/placements.csv")
        .query("site==5 and placement=='card'")
        .station_m.item()
    )
    s = section.station_m.to_numpy()
    widths = np.r_[card.wet_width_m, section.across_stream_span_m]
    width = np.interp(station, np.r_[s5, s], widths)
    u = 2 * np.abs(offset) / width
    alpha = np.clip((station - s[0]) / (s[1] - s[0]), 0, 1)
    scale = (1 - alpha) * shape_weight(u, *picks["G"]) + alpha * shape_weight(u, *picks["I"])
    return card.avg_max_riffle_cm / 100 * scale, width


def build():
    check_drawings()
    net = pd.read_csv(DATA / "network.csv")
    p = np.vstack((net[["x0", "y0"]].to_numpy(), net[["x1", "y1"]].to_numpy()[-1]))
    unit = np.diff(p, axis=0) / net.length_m.to_numpy()[:, None]
    line = LineString(np.vstack([p[0] - 40 * unit[0], p, p[-1] + 40 * unit[-1]]))
    with rasterio.open(DATA / "elevation.tif") as r:
        if r.crs.to_epsg() != 3157 or r.res != (1, 1):
            raise ValueError("Grid has changed")
        dem = r.read(1, masked=True)
        dropraster = np.zeros(dem.shape, dtype=np.float64)
        tf = r.transform
        row, col = np.nonzero(rasterize([(line.buffer(10), 1)], dem.shape, transform=tf))
        xy = points(*rasterio.transform.xy(tf, row, col))
        lateral = distance(line, xy)
        station = line_locate_point(line, xy) - 40
        change, width = depression(station, lateral)
        if not np.all((change >= 0) & (change <= 0.300001) & (width <= 18)):
            raise ValueError("Review historical geometry before extending")
        zref = np.interp(
            station,
            np.r_[net.station_start_m, net.station_end_m.iloc[-1]],
            np.r_[net.smoothed_z0_m, net.smoothed_z1_m.iloc[-1]],
        )
        # Same bank taper as the earlier 30 cm control, now tested at DEM pixel scale.
        zref += np.where(
            station < 0,
            -station * net.slope.iloc[0],
            -np.maximum(0, station - net.station_end_m.iloc[-1]) * net.slope.iloc[-1],
        )
        taper = np.clip((zref + 0.35 - dem[row, col]) / 0.35, 0, 1)
        dropraster[row, col] = change * taper
    with np.load(CACHE / "mesh.npz") as f:
        mesh = dict(f)
    triangles = (mesh["xy"] + mesh["origin"])[mesh["cells"]]
    lower, baseline = triangle_means(triangles, tf, [dropraster, dem]).T
    np.testing.assert_allclose(baseline, mesh["z"], rtol=0, atol=1e-8)
    mesh["z_area"] = mesh["z"].copy()
    mesh["relief_m"] = lower
    mesh["z"] = mesh["z_area"] - lower
    print("Lowered cells", np.sum(lower > 0), "max change", lower.max())
    TARGET.mkdir(exist_ok=True, parents=True)
    path = TARGET / "mesh.npz"
    if path.exists():
        with np.load(path) as f:
            for k, param in mesh.items():
                np.testing.assert_allclose(param, f[k], rtol=0, atol=1e-10)
    else:
        np.savez_compressed(path, **mesh)
    a = np.linspace(0, net.station_end_m.iloc[-1], 581)
    amount, width = depression(a, 0)
    pd.DataFrame(
        {"station_m": a, "scenario_width_m": width, "axis_relief_before_taper_m": amount}
    ).to_csv(SHAPE / "relief_width.csv", index=False, float_format="%.11g")


if __name__ == "__main__":
    build()
