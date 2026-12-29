"""Place approximate minimum drift labels from ARIS 00292, page 19.

These estimates describe two spreads on the same traverse. They do not sample
the modern creek bottom. Unknown survey registration prevents use as cell depths.
"""

import argparse
import json

import numpy as np
import pandas as pd
from historical import FT, HERE, STUDY, fit, locate, workings
from pyproj import Proj, Transformer
from shapely import LineString, Point
from shapely.ops import substring

# Page 19 at pdftoppm -scale-to 16400. Plan x east, y south. Scale bar and
# actual north arrow are measured at half this size (8200 pixels page width).
METRES = 5280 * FT / (2 * 1277)
SHAFTS = np.array([[3554, 6084], [4572, 5502]]) * [METRES, -METRES]
# Coordinates in the crop at x 4050 y 4920 in the full-size rendering.
CROP = [4050, 4920]
# Transit line T47 to T50. Use the slightly bent geophone spread for a
# separate check of the approximate offsets printed in the findings table.
PATH = LineString(
    [(487, 124), (456, 227), (469, 298), (470, 407), (503, 461), (558, 519), (560, 553)]
)
# shot, arrow, nominal distance from shot (ft), spot height (ft),
# minimum drift (ft), maximum rock elevation (ft), from p. 8.
RESULTS = [(3, (448, 227), 300, 3095, 148, 2947), (2, (473, 336), 500, 3071, 205, 2866)]


def registrations():
    plan, ground = workings()
    melvin = ground[0]
    lon, lat = Transformer.from_crs(3157, 4326, always_xy=True).transform(*melvin)
    convergence = Proj(3157).get_factors(lon, lat).meridian_convergence
    angle = np.radians(convergence) + np.arctan2(3, 1074)
    a, b = np.cos(angle), np.sin(angle)
    # Estimated No.2 shaft structure on PF014838, 450 dpi. Cross-check only.
    sanderson = locate(np.array([12530, -2825]) * 0.2032, fit(plan, ground))
    targets = np.vstack([melvin, sanderson])
    return {
        "Melvin and north": (SHAFTS[0], melvin, np.array([[a, b], [-b, a]])),
        "two shaft check": fit(SHAFTS, targets),
    }


def build():
    net = pd.read_csv(STUDY / "derived/network.csv")
    route = LineString([*zip(net.x0, net.y0, strict=True), (net.x1.iloc[-1], net.y1.iloc[-1])])
    zone = substring(route, 7 / 20, 8 / 20, normalized=True)
    url = json.loads((HERE / "historical_sources.json").read_text())["aris00292.pdf"]["url"]
    cases = registrations()
    mismatch = np.linalg.norm(
        locate(SHAFTS[1], cases["Melvin and north"]) - locate(SHAFTS[1], cases["two shaft check"])
    )
    print(f"Sanderson shaft check {mismatch:.1f} m")
    rows = []
    for shot, arrow, distance, height, drift, rock in RESULTS:
        assert height - drift == rock
        s = distance * FT / METRES
        along = PATH.interpolate(s if shot == 3 else -s)
        for method, reg in cases.items():
            for reading, xy in [("arrow", arrow), ("offset along spread", along.coords[0])]:
                pixel = np.add(CROP, xy)
                p = Point(locate(pixel * [METRES, -METRES], reg))
                rows.append(
                    {
                        "spread": f"V{shot}",
                        "method": method,
                        "position": reading,
                        "plan_x_px": pixel[0],
                        "plan_y_px": pixel[1],
                        "east_m": p.x,
                        "north_m": p.y,
                        "crs": "EPSG:3157",
                        "nearest_station_m": route.project(p),
                        "route_offset_m": route.distance(p),
                        "distance_z08_m": zone.distance(p),
                        "source_surface_ft": height,
                        "source_minimum_drift_ft": drift,
                        "source_maximum_rock_ft": rock,
                        "minimum_drift_m": drift * FT,
                        "vertical_datum": "Unspecified",
                        "qualifier": "M.V. Unresolved first arrivals",
                        "start": "1959-10-09",
                        "end": "1959-11-04",
                        "source": url + "#page=8",
                        "plan": url + "#page=19",
                    }
                )
    table = pd.DataFrame(rows)
    assert table.distance_z08_m.lt(100).all()
    return table


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    table = build()
    target = HERE / "drift1959.csv"
    csv = table.to_csv(index=False, float_format="%.5f", lineterminator="\n")
    if args.write:
        target.write_text(csv)
    elif target.read_text() != csv:
        raise ValueError("Historical registration changed")
    print(target.name, len(table))
