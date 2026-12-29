"""Check the federal field transcription and locate Godin's schematic sampling sites."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from pyproj import Transformer
from shapely.geometry import LineString, Point
from shapely.ops import linemerge

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[1]
PDF_HASH = "bc2be8a53a477b12fb1963a6f8b1798722e728ca620198c32f77c5d2234df9b6"
# Figure 1. Top-left pixel of the 360 dpi crop specified in README.md is (0, 0).
CONTROLS = np.array([[258, 253], [746, 736], [778, 743]])  # Everton, Ramos, Wingdam
SITES = np.array([[267, 205], [277.5, 279], [698, 670.5]])
SCALE = 3000 / np.hypot(93 - 81, 982 - 123)
MOUTHS = [700871633, 700873222, 700873540]
UNNAMED = [700871685, 700872558, 700872768]


def field_checks():
    table = pd.read_csv(HERE / "field.csv")
    np.testing.assert_array_equal(table.date, "1987-06-16")
    np.testing.assert_array_equal(table.site, [1, 2, 2, 2, 3, 3, 3, 4, 4, 4])
    np.testing.assert_array_equal(table.position, ["single", *(["left", "center", "right"] * 3)])
    np.testing.assert_array_equal(table.watercourse, ["Everton Creek"] + ["Lightning Creek"] * 9)
    np.testing.assert_array_equal(table.q_m3_s.dropna().index, [0, 2, 5])
    np.testing.assert_allclose(table.pH, [8.1, 7.7, 7.8, np.nan, 7, 7.8, 7, 7.9, 7.8, 7.8])
    stats = table.groupby("site")
    np.testing.assert_array_equal(stats.q_m3_s.count(), [1, 1, 1, 0])
    np.testing.assert_array_equal(stats.temperature_c.count(), [1, 2, 3, 3])
    np.testing.assert_array_equal(stats.temperature_c.nunique(), 1)
    np.testing.assert_allclose(stats.temperature_c.first(), [8, 9.5, 11, 13])
    flows = stats.q_m3_s.first()
    np.testing.assert_allclose(flows, [0.01, 3.95, 4.70, np.nan])
    np.testing.assert_allclose(
        table.conductivity_uS_cm, [129, 77, 77, np.nan, 89, 88, 89, 94, 94, 94]
    )
    print(
        f"Flow difference {flows[3] - flows[2]:+.2f} m³/s or {100 * (flows[3] / flows[2] - 1):+.2f}%"
    )


def atlas(path):
    """Keep mainstem geometry and tributary mouth vertices for offline checks."""
    source = json.loads(path.read_text())
    record = next(
        s
        for s in json.loads((STUDY / "sources.json").read_text())["sources"]
        if s["file"] == path.name
    )
    for key in ("timeStamp", "links"):
        source.pop(key, None)
    payload = json.dumps(source, sort_keys=True, separators=(",", ":")).encode()
    if hashlib.sha256(payload).hexdigest() != record["payload_sha256"]:
        raise ValueError("Review the changed Freshwater Atlas data before using it")
    data = []
    for feature in source["features"]:
        p = feature["properties"]
        key = p["LINEAR_FEATURE_ID"]
        points = feature["geometry"]["coordinates"]
        if key in MOUTHS + UNNAMED:
            np.testing.assert_equal(p["DOWNSTREAM_ROUTE_MEASURE"], 0)
            points = points[:1]
        elif p["BLUE_LINE_KEY"] != 356362152 or not 13000 < p["DOWNSTREAM_ROUTE_MEASURE"] < 17000:
            continue
        for xyz in points:
            data.append([key, p["GNIS_NAME"] or "Unnamed", p["STREAM_ORDER"], *xyz])
    columns = ["id", "stream", "order", "east_26910_m", "north_26910_m", "atlas_z_m"]
    return (
        pd.DataFrame(data, columns=columns).sort_values("id", kind="stable").reset_index(drop=True)
    )


def fit(points, target, use):
    """Least-squares similarity from image (y down) to projected metres (north up)."""
    z = points[:, 0] - 1j * points[:, 1]
    w = target[:, 0] + 1j * target[:, 1]
    dz = z[use] - z[use].mean()
    scale = np.vdot(dz, w[use] - w[use].mean()) / np.vdot(dz, dz)
    shift = w[use].mean() - scale * z[use].mean()
    residual = abs(w - (scale * z + shift))
    positions = scale * (SITES[:, 0] - 1j * SITES[:, 1]) + shift
    return np.column_stack([positions.real, positions.imag]), abs(scale), residual


def locate(data, line):
    tr = Transformer.from_crs(26910, 3157, always_xy=True)
    x, y = tr.transform(data.east_26910_m, data.north_26910_m, errcheck=True)
    t = data.assign(x=x, y=y)
    main = t[t.stream == "Lightning Creek"]
    river = linemerge([g[["x", "y"]].to_numpy() for _, g in main.groupby("id")])
    if river.geom_type != "LineString":
        raise ValueError("Discontinuous Freshwater Atlas mainstem")
    if river.coords[0][0] < river.coords[-1][0]:
        river = river.reverse()
    outlet = river.project(Point(line.coords[-1]))
    tributaries = t[t.stream != "Lightning Creek"].set_index("id")
    target = tributaries.loc[MOUTHS, ["x", "y"]].to_numpy()
    for key, row in tributaries.iterrows():
        p = Point(row.x, row.y)
        np.testing.assert_allclose(river.distance(p), 0, atol=1e-6)
        print(
            f"{key} {row.stream} nearest model m {line.project(p):.1f}, offset {line.distance(p):.1f}"
        )
    rows = []
    for name, use in [("Everton+Ramos", [0, 1]), ("Everton+Wingdam", [0, 2]), ("all", [0, 1, 2])]:
        estimates, scale, residual = fit(CONTROLS, target, use)
        if name == "Everton+Ramos":
            np.testing.assert_allclose(scale, SCALE, rtol=0.01)
        for site, xy in enumerate(estimates, start=1):
            point = Point(xy)
            d = river.project(point) - outlet
            if site == 2 and not 0 < line.project(point) < line.length * 7 / 20:
                raise ValueError("Reassess upstream site's relation to Zone 08")
            if site == 3 and d <= 0:
                raise ValueError("Reassess downstream site's relation to the modeled outlet")
            rows.append(
                {
                    "registration": name,
                    "site": site,
                    "map_east_3157_m": xy[0],
                    "map_north_3157_m": xy[1],
                    "nearest_model_station_m": line.project(point) if site == 2 else np.nan,
                    "model_offset_m": line.distance(point) if site == 2 else np.nan,
                    "fwa_from_outlet_m": d if site != 1 else np.nan,
                    "fwa_offset_m": river.distance(point) if site != 1 else np.nan,
                    "m_per_pixel": scale,
                    "error_everton_m": residual[0],
                    "error_ramos_m": residual[1],
                    "error_wingdam_m": residual[2],
                }
            )
    return pd.DataFrame(rows)


def table(path, fresh, write):
    if write:
        fresh.to_csv(path, index=False, float_format="%.8f")
    data = pd.read_csv(path)
    pd.testing.assert_frame_equal(fresh, data, check_dtype=False, atol=1e-6, rtol=0)
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Rebuild the map tables from raw FWA")
    parser.add_argument(
        "--pdf", type=Path, help="Check the source PDF against the transcribed issue"
    )
    args = parser.parse_args()
    if args.pdf and hashlib.sha256(args.pdf.read_bytes()).hexdigest() != PDF_HASH:
        raise ValueError("Federal publication differs from the recorded PDF")
    field_checks()
    raw = STUDY / "raw/fwa.geojson"
    path = HERE / "atlas.csv"
    data = table(path, atlas(raw), args.write) if args.write or raw.exists() else pd.read_csv(path)
    n = pd.read_csv(STUDY / "derived/network.csv")
    line = LineString([*zip(n.x0, n.y0, strict=True), (n.x1.iloc[-1], n.y1.iloc[-1])])
    result = table(HERE / "positions.csv", locate(data, line), args.write)
    print(result[result.site != 1].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
