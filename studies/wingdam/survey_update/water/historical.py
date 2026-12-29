"""Recalculate the scale, registration and graphic dimensions of two 1938 sections.

Manual readings from the cited scans are embedded below. No survey pixels, depth
soundings or vertical transformation are invented. Run with --write to publish CSVs.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from pyproj import Transformer
from shapely.geometry import LineString, Point
from shapely.ops import substring

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[1]
PROJECT = Transformer.from_crs(26910, 3157, always_xy=True)
FT = 0.3048
PLAN = "https://propertyfile.gov.bc.ca/reports/PF014838.pdf"
SECTIONS = "https://propertyfile.gov.bc.ca/reports/PF014812.pdf"
GRID = "https://cdn-ceo-ca.s3.amazonaws.com/1hinbsc-1epmr3b-OMM-Omineca-First43101.pdf#page=22"
CHECK = "https://apps.nrs.gov.bc.ca/pub/aris/Report/36142.pdf/#page=27"

# PF014838, rendered at 450 dpi. (x,y) offsets in the full page, y positive down.
OFFSETS = {"I": (7490, 1540), "G": (13100, 1230), "A": (8270, 1690)}
# Section, dot x/y relative to its plan crop, x/y in Fig. 3 crop at 216 dpi.
CONTROLS = [
    ("I4A", 301, 274, 308, 893),
    ("I1", 322, 378, 321, 902),
    ("I2", 343, 478, 332, 907),
    ("I3", 369, 590, 344, 915),
    ("G4", 568, 443, 854, 356),
    ("G3", 841, 620, 896, 347),
    ("G2", 1033, 881, 939, 353),
    ("G6", 1280, 1360, 1008, 377),
]
# Fig. 5 inset of ARIS 36142. Check only. Positions refer to mapped shaft symbols.
SHAFTS = [("Melvin", 740, 435, 1307, 200), ("No.1", 510, 587, 1247, 347)]


def plan(k, x, y):
    u, v = OFFSETS[k[0]]
    return np.array([u + x, -(v + y)]) * (3600 * 0.0254 / 450)


def metric(x, y):
    # Grid datum inferred from the companion NAD83 zone 10 map, not labelled in Fig. 3.
    return np.array(
        PROJECT.transform(569000 + (x - 373) * 500 / 324, 5877500 + (939 - y) * 500 / 324)
    )


def estimate(points):
    """No reflection and no matching to today's stream."""
    xy = np.array([plan(k, x, y) for k, x, y, _, _ in points])
    obs = np.array([metric(x, y) for *_, x, y in points])
    return fit(xy, obs)


def fit(xy, obs):
    center, origin = xy.mean(0), obs.mean(0)
    q, r = xy - center, obs - origin
    a = np.sum(q * r) / np.sum(q**2)
    b = np.sum(q[:, 0] * r[:, 1] - q[:, 1] * r[:, 0]) / np.sum(q**2)
    return center, origin, np.array([[a, b], [-b, a]])


def locate(position, reg, fixed=False):
    center, origin, rotation = reg
    if fixed:
        rotation = rotation / np.linalg.norm(rotation[0])
    return (position - center) @ rotation + origin


def controls(reg):
    rows = []
    for k, x, y, u, v in CONTROLS + SHAFTS:
        hold = k in ("Melvin", "No.1")
        pos = plan("A" if hold else k, x, y)
        obs = (
            np.array(
                PROJECT.transform(569000 + (u - 982) * 200 / 535, 5877600 + (453 - v) * 200 / 536)
            )
            if hold
            else metric(u, v)
        )
        pred = locate(pos, reg)
        rows.append(
            {
                "mark": k,
                "role": "shaft check" if hold else "borehole fit",
                "plan_x_px_450dpi": round(pos[0] / 0.2032),
                "plan_y_px_450dpi": round(-pos[1] / 0.2032),
                "map_crop_x_px": u,
                "map_crop_y_px": v,
                "reference_east_m": obs[0],
                "reference_north_m": obs[1],
                "fitted_east_m": pred[0],
                "fitted_north_m": pred[1],
                "residual_m": np.linalg.norm(pred - obs),
                "crs": "EPSG:3157",
                "map_source": CHECK if hold else GRID,
            }
        )
    return pd.DataFrame(rows)


def workings():
    """Matching features on the 1938 plan and ARIS 36142, without Fig. 3.

    The four underground matches are approximate junctions and ends of the
    2nd and 3rd crosscuts west of Melvin. Both drawings may share sources.
    """
    # ARIS Fig. 5, PDF page 27, 450 dpi cropped at (4950, 2340), y increasing down.
    # Melvin, RD2 junction and end, RD3 junction and end in this order.
    x, y = np.array([(1748, 95), (1214, 840), (1300, 992), (667, 1454), (542, 1364)]).T
    obs = np.array(
        PROJECT.transform(569000 + (x - 1213) * 200 / 886, 5877600 + (514 - y) * 200 / 887)
    ).T
    # PF014838 at 300 dpi cropped at (3670, 905). Melvin as in shaft check.
    marks = np.array([(1669, 622), (1628, 772), (1045, 673), (1044, 568)])
    xy = np.vstack([plan("A", 740, 435), (marks + [3670, 905]) * [FT, -FT]])
    return xy, obs


def independent(line):
    xy, obs = workings()
    cases = {"five workings marks": fit(xy, obs)}
    # Nominal 1:3600 scale. Orientation assumes the PF014838 3000S grid line
    # (at 160 dpi, 295/150 to 1988/1830) parallel to modern grid east.
    for delta in (0, -2, 2):
        angle = np.arctan2(1680, 1693) + np.deg2rad(delta)
        a, b = np.cos(angle), np.sin(angle)
        cases[f"Melvin and mine grid {delta:+d} degrees"] = (
            xy[0],
            obs[0],
            np.array([[a, b], [-b, a]]),
        )
    rows = []
    for method, reg in cases.items():
        a, b = reg[2][0]
        residual = np.linalg.norm(locate(xy, reg) - obs, axis=1)
        for k, c in CROSSINGS.items():
            p = Point(locate(plan(k, *c["center"]), reg))
            zone = 18 if k == "I" else 8
            segment = substring(line, (zone - 1) / 20, zone / 20, normalized=True)
            rows.append(
                {
                    "method": method,
                    "section": k,
                    "zone_reference": f"Z{zone:02}",
                    "station_m": line.project(p),
                    "route_offset_m": line.distance(p),
                    "distance_to_zone_m": segment.distance(p),
                    "east_m": p.x,
                    "north_m": p.y,
                    "crs": "EPSG:3157",
                    "rotation_deg": np.degrees(np.arctan2(b, a)),
                    "scale_nominal_ratio": np.hypot(a, b),
                    "five_mark_rms_m": np.sqrt(np.mean(residual**2)),
                    "max_residual_m": residual.max(),
                    "plan": PLAN,
                    "reference_map": CHECK,
                }
            )
    return pd.DataFrame(rows)


# Plan centerline crossings and slope checks on the 450 dpi crops. These are
# separate from the sections themselves. The two secants bound local curvature.
CROSSINGS = {
    "I": {
        "center": (355, 532),
        "axis": (148, 690),
        "secants": [(260, 462, 450, 616), (145, 417, 570, 689)],
        "banks": [(341, 464), (371, 594)],
    },
    "G": {
        "center": (900, 722),
        "axis": (758, 1287),
        "secants": [(742, 752, 1030, 694), (550, 767, 1260, 642)],
        "banks": [(879, 688), (921, 756)],
    },
}

# PF014812 native PDF images at 200 dpi. Black bottom stroke center and waterline
# intersections, not just blue ink extrema. Distances are in the section plane.
PROFILES = {
    "I": {
        "page": 88,
        "wells": "I-2 to I-3",
        "well_years": "1934",
        "pixels": (2204, 1173),
        "xgrid": (677, 877),
        "ygrid": (485, 688),
        "ref_ft": 3100,
        "level": 642,
        "rock": 859,
        "ink": (698, 783),
        "bottom": [
            (681, 642),
            (685, 643.5),
            (690, 646),
            (695, 648),
            (700, 648.5),
            (710, 650),
            (720, 651),
            (730, 652),
            (735, 652),
            (745, 651),
            (760, 651),
            (770, 650),
            (780, 648),
            (785, 646),
            (790, 642),
        ],
        "lithology": "Boulder clay above gravel and clay",
        "rock_note": "Solid rock contact interpreted between holes",
    },
    "G": {
        "page": 95,
        "wells": "G-3 to G-2",
        "well_years": "1933",
        "pixels": (2205, 1178),
        "xgrid": (670, 870),
        "ygrid": (487, 690),
        "ref_ft": 3100,
        "level": 503,
        "rock": 712,
        "ink": (838, 903),
        "bottom": [
            (830, 503),
            (835, 506),
            (840, 509),
            (845, 512.5),
            (850, 515),
            (855, 517),
            (860, 518),
            (865, 519),
            (870, 519.5),
            (875, 518.5),
            (880, 516),
            (885, 514),
            (890, 512.5),
            (895, 511),
            (900, 509.5),
            (905, 508),
            (910, 506),
            (915, 504),
            (917, 503),
        ],
        "lithology": "Clay at center where boulder clay tapers out, sand and gravel deeper",
        "rock_note": "Dashed inferred rock contact, G-2 offset from section",
    },
}


def inspect_section(k, reg, line):
    p, c = PROFILES[k], CROSSINGS[k]
    pos = plan(k, *c["center"])
    xy = locate(pos, reg)
    point = Point(xy)
    zone = 18 if k == "I" else 8
    segment = substring(line, (zone - 1) / 20, zone / 20, normalized=True)
    station = line.project(point)
    mpx = 100 * FT / np.subtract(*p["xgrid"][::-1])
    mpy = 100 * FT / np.subtract(*p["ygrid"][::-1])
    water = p["level"]
    bottom = np.array(p["bottom"])
    z = bottom[:, 1] - water
    depth = z.max() * mpy
    width = (bottom[-1, 0] - bottom[0, 0]) * mpx
    width_ink = (p["ink"][1] - p["ink"][0]) * mpx
    section = np.array(c["axis"], float)
    section /= np.linalg.norm(section)
    proj = []
    for x1, y1, x2, y2 in c["secants"]:
        flow = np.array([x2 - x1, y2 - y1])
        proj.append(abs(section[0] * flow[1] - section[1] * flow[0]) / np.linalg.norm(flow))
    # A pen stroke per vertical pick is an illustrative reading tolerance.
    d_edit = 2 * 3 * mpy
    bedrock = (p["rock"] - bottom[:, 1].max()) * mpy
    level_ft = p["ref_ft"] - (water - p["ygrid"][0]) * mpy / FT
    loo = max(
        np.linalg.norm(locate(pos, estimate(CONTROLS[:i] + CONTROLS[i + 1 :])) - xy)
        for i in range(len(CONTROLS))
    )
    row = {
        "section": k,
        "zone_reference": f"Z{zone:02}",
        "station_m": station,
        "east_m": xy[0],
        "north_m": xy[1],
        "crs": "EPSG:3157",
        "route_offset_m": line.distance(point),
        "distance_to_zone_m": segment.distance(point),
        "shift_fixed_scale_m": np.linalg.norm(locate(pos, reg, True) - xy),
        "shift_omit_one_max_m": loo,
        "drawing_date": "1938-02-03",
        "holes": p["wells"],
        "hole_years": p["well_years"],
        "horizontal_m_per_px": mpx,
        "vertical_m_per_px": mpy,
        "drawn_waterline_local_ft": level_ft,
        "drawn_waterline_local_m": level_ft * FT,
        "height_half_range_m": d_edit / 2,
        "vertical_datum": "Unspecified",
        "along_section_span_m": width,
        "color_only_span_m": width_ink,
        "plan_band_along_section_m": np.linalg.norm(np.subtract(*c["banks"])) * 0.2032,
        "section_angle_to_creek_deg": np.degrees(np.arcsin(proj[0])),
        "across_stream_span_m": width * proj[0],
        "across_stream_alternate_secant_m": width * proj[1],
        "drawn_blue_height_m": depth,
        "paired_height_half_range_m": d_edit,
        "drawn_bed_to_rock_m": bedrock,
        "contact_half_range_m": 8 * mpy,
        "substrate": p["lithology"],
        "rock_contact": p["rock_note"],
        "field_depth_m": None,
        "observed_stage_m": None,
        "modern_bed_elevation_m": None,
        "status": "Historical graphic only. Unknown hydraulic state and survey precision.",
        "source": f"{SECTIONS}#page={p['page']}",
        "plan": PLAN,
    }
    profile = pd.DataFrame(
        {
            "section": k,
            "x_px": bottom[:, 0],
            "bed_stroke_y_px": bottom[:, 1],
            "top_y_px": water,
            "along_section_m": (bottom[:, 0] - bottom[0, 0]) * mpx,
            "graphic_thickness_m": z * mpy,
        }
    )
    return row, profile


def build():
    net = pd.read_csv(STUDY / "derived/network.csv")
    line = LineString([*zip(net.x0, net.y0, strict=True), (net.x1.iloc[-1], net.y1.iloc[-1])])
    reg = estimate(CONTROLS)
    ties = controls(reg)
    sections, profiles = zip(*(inspect_section(k, reg, line) for k in PROFILES), strict=True)
    table = pd.DataFrame(sections)
    assert (ties.iloc[:8].residual_m < 5).all() and (ties.iloc[8:].residual_m < 15).all()
    assert table.iloc[0].distance_to_zone_m < 5 and 65 < table.iloc[1].distance_to_zone_m < 85
    assert table[["field_depth_m", "observed_stage_m", "modern_bed_elevation_m"]].isna().all().all()
    assert table.drawn_bed_to_rock_m.between(25, 35).all()
    check = independent(line)
    assert check.iloc[0].five_mark_rms_m < 4
    np.testing.assert_allclose(check.station_m[:2], table.station_m, atol=2, rtol=0)
    return {
        "historical_sections.csv": table,
        "historical_picks.csv": pd.concat(profiles, ignore_index=True),
        "historical_controls.csv": ties,
        "historical_location_check.csv": check,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for name, table in build().items():
        csv = table.to_csv(index=False, float_format="%.5f", lineterminator="\n")
        if args.write:
            (HERE / name).write_text(csv)
        elif csv != (HERE / name).read_text():
            raise ValueError(f"{name} has changed")
        print(name, len(table))
