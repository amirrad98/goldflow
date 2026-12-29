"""Read the mapped creek edges and SL15-5 section in Frontier figures 2 and 7.

Requires Poppler pdftocairo and the original ARIS 36142 under studies/wingdam/raw.
Output elevations are metres as drawn. No creek stage or immersed bed is assigned.
"""

import argparse
import hashlib
import json
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
from pyproj import Transformer
from shapely.geometry import LineString

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[1]
PDF = STUDY / "raw/aris36142.pdf"
SOURCE = json.loads((HERE / "historical_sources.json").read_text())[PDF.name]
TO_LOCAL = Transformer.from_crs(26910, 3157, always_xy=True)


def paths(folder, page):
    file = folder / f"page-{page}.svg"
    subprocess.run(
        ["pdftocairo", "-svg", "-f", str(page), "-l", str(page), str(PDF), str(file)], check=True
    )
    return [e for e in ET.parse(file).getroot().iter() if e.tag.endswith("}path")]


def lines(element):
    """Return separate straight paths, preserving the page-space transform."""
    a, b, c, d, e, f = map(float, element.get("transform", "matrix(1,0,0,1,0,0)")[7:-1].split(","))
    data = element.get("d")
    if re.search("[A-KN-Z]", data):
        raise ValueError("Expected straight map lines")
    for part in data.split("M")[1:]:
        points = np.fromstring(part.replace("L", " "), sep=" ").reshape(-1, 2)
        yield points @ np.array([[a, b], [c, d]]) + [e, f]


def rgb(element):
    values = re.findall(r"([0-9.]+)%", element.get("stroke", ""))
    return tuple(round(float(v) * 2.55) for v in values)


def by_color(items, target):
    return [part for e in items if rgb(e) == target for part in lines(e)]


def register(plan):
    # Fig 2, 50 m marginal grid from 568400 to 569100 and 5877050 to 5877600.
    # End-tick calibration is checked against all intervening ticks.
    tx = np.array(
        [
            147.121094,
            203.820312,
            260.519531,
            317.218750,
            373.921875,
            430.621094,
            487.320312,
            544.019531,
            600.660156,
            657.359375,
            714.058594,
            770.761719,
            827.460938,
            884.160156,
            940.859375,
        ]
    )
    ty = np.array(
        [
            68.640625,
            125.339844,
            182.039062,
            238.679688,
            295.378906,
            352.078125,
            408.78125,
            465.480469,
            522.179688,
            578.878906,
            635.578125,
            692.21875,
        ]
    )

    def metric(points):
        x, y = points.T
        return np.array(
            TO_LOCAL.transform(
                568400 + (x - tx[0]) * 700 / np.ptp(tx), 5877600 - (y - ty[0]) * 550 / np.ptp(ty)
            )
        ).T

    for t in (tx, ty):
        np.testing.assert_allclose(
            (t - t[0]) * (len(t) - 1) * 50 / np.ptp(t), np.arange(len(t)) * 50, atol=0.05
        )
    bank1, bank2 = [LineString(metric(p)) for p in by_color(plan, (1, 204, 255)) if len(p) > 100]
    (survey,) = [
        LineString(metric(p))
        for p in by_color(plan, (255, 1, 1))
        if p[:, 0].min() > 680 and p[:, 1].min() < 110 and len(p) > 3
    ]
    assert 225 < survey.length < 226 and survey.coords[0][1] < survey.coords[-1][1]
    return bank1, bank2, survey


def profiles(items):
    # Fig. 7 horizontal grid 0–220 m NNE, elevation 940–870 m.
    def scale(points):
        x, y = points.T
        return np.column_stack(
            (
                (x - 225.921875) * 220 / (1473.1640625 - 225.921875),
                940 - (y - 177.87890625) * 70 / (574.7265625 - 177.87890625),
            )
        )

    def curve(color):
        (path,) = by_color(items, color)
        data = scale(path)
        if not np.all(np.diff(data[:, 0]) > 0):
            raise ValueError("Ambiguous profile")
        return data

    surface = curve((0, 255, 0))
    interface = curve((0, 255, 255))
    rock = curve((255, 0, 0))
    phones = []
    for element in items:
        if rgb(element) != (0, 0, 0) or len(element.get("d")) > 155 or "C" in element.get("d"):
            continue
        for p in lines(element):
            if (
                len(p) == 4
                and np.allclose(p[0], p[-1])
                and 3.95 < np.ptp(p[:, 0]) < 4.0
                and 4.20 < np.ptp(p[:, 1]) < 4.29
            ):
                phones.append(p[0])
    assert len(phones) == 24
    return surface, interface, rock, scale(np.array(phones))


def crossing(route, edges, section):
    b1, b2, sl = edges
    surface, interface, rock, phones = section
    length = surface[-1, 0]
    assert abs(length - sl.length) < 0.05

    def measure(item):
        point = sl.intersection(item)
        if point.geom_type != "Point":
            raise ValueError("Unexpected crossing")
        return sl.project(point) * length / sl.length

    left, right = sorted([measure(b1), measure(b2)])
    center = measure(route)
    assert left < center < right
    marks = {left: "mapped edge SSW", right: "mapped edge NNE", center: "route crossing"}
    for i, (s, _) in enumerate(phones, 1):
        if left - 12 < s < right + 12:
            marks[s] = f"geophone {i}"
    for s, _ in surface:
        if left - 10 < s < right + 10 and min(abs(s - m) for m in marks) > 0.005:
            marks[s] = "surface vertex"
    rows = []
    for s, label in sorted(marks.items()):
        xy = sl.interpolate(s / length, normalized=True)
        top, base, contact = (np.interp(s, *curve.T) for curve in (surface, interface, rock))
        rows.append(
            {
                "feature": label,
                "sl15_5_m_nne": s,
                "station_m": route.project(xy),
                "route_offset_m": route.distance(xy),
                "east_m": xy.x,
                "north_m": xy.y,
                "crs": "EPSG:3157",
                "between_mapped_edges": bool(left <= s <= right),
                "drawn_surface_m": top,
                "first_refractor_m": base,
                "interpreted_rock_m": contact,
                "surface_to_rock_m": top - contact,
                "stage_m": None,
                "observed_bed_depth_m": None,
                "field_window": "2015-04-08/2015-04-14",
                "vertical_datum": "Unspecified",
            }
        )
    df = pd.DataFrame(rows)
    assert df.loc[df.between_mapped_edges].surface_to_rock_m.between(34, 39).all()
    print("Plan and profile lengths", sl.length, length)
    return df


def spans(edges):
    # Shared transects 7–12. The sampling lines originate in the 2014 optical check.
    data = pd.read_csv(HERE.parent / "rock/technical.csv")
    rows = []
    for t in data[(data.zone == 18) & data.section.between(7, 12)].itertuples():
        normal = np.array([t.ux, t.uy])
        along = np.array([t.uy, -t.ux])
        origin = np.array([t.x_m, t.y_m])

        def section(shift, origin=origin, along=along, normal=normal):
            line = LineString([origin + shift * along + d * normal for d in (-70, 70)])
            points = [line.intersection(edge) for edge in edges[:2]]
            if any(p.geom_type != "Point" or p.is_empty for p in points):
                raise ValueError("Multiple bank crossings")
            return sorted(line.project(p) - 70 for p in points)

        lo, hi = section(0)
        rows.append(
            {
                "zone": 18,
                "section": t.section,
                "station_m": t.station_m,
                "edge_min_offset_m": lo,
                "edge_max_offset_m": hi,
                "mapped_span_m": hi - lo,
                "upstream4_m": np.diff(section(-4))[0],
                "downstream4_m": np.diff(section(4))[0],
                "optical_span_m": t.optical_span_m,
                "source": SOURCE["url"] + "#page=60",
            }
        )
    assert len(rows) == 6
    return pd.DataFrame(rows)


def build():
    if hashlib.sha256(PDF.read_bytes()).hexdigest() != SOURCE["sha256"]:
        raise ValueError("ARIS source changed")
    net = pd.read_csv(STUDY / "derived/network.csv")
    route = LineString([*zip(net.x0, net.y0, strict=True), (net.x1.iloc[-1], net.y1.iloc[-1])])
    with tempfile.TemporaryDirectory() as tmp:
        edges = register(paths(Path(tmp), 60))
        section = profiles(paths(Path(tmp), 65))
    return {
        "seismic_crossing.csv": crossing(route, edges, section),
        "seismic_spans.csv": spans(edges),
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
            raise ValueError(name + " changed")
        print(name, len(table))
