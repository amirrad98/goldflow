"""Measure distances to the two reporting lines and the coupled wet domain.

This script exports geological context only. It cannot produce a trapping patch.
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import shapely as sh
from pyproj import Transformer
from shapely.geometry import mapping, shape
from shapely.ops import substring

from goldflow.hydrology.streamlines import Triangles

if __package__:
    from .extract import HERE, STUDY, from_archive
else:
    from extract import HERE, STUDY, from_archive

DERIVED = STUDY / "derived"
WATER = STUDY.parents[1] / "outputs/wingdam_cycles/flow/cells.npz"
TARGETS = (8, 18)
CRS = 3157


def geometry():
    df = pd.read_csv(DERIVED / "network.csv")
    np.testing.assert_allclose(
        df[["x0", "y0"]].values[1:], df[["x1", "y1"]].values[:-1], atol=1e-7, rtol=0
    )
    route = sh.LineString([*zip(df.x0, df.y0, strict=True), (df.x1.iloc[-1], df.y1.iloc[-1])])
    parts = {k: substring(route, (k - 1) / 20, k / 20, normalized=True) for k in TARGETS}

    def layer(name):
        feature_set = json.loads((DERIVED / name).read_text())
        if feature_set["crs"] != "EPSG:3157":
            raise ValueError("Expected spatial layers in EPSG:3157")
        return [(v["properties"], shape(v["geometry"])) for v in feature_set["features"]]

    (fault,) = [g for a, g in layer("faults.json") if str(a["FAULT_ID"]) == "41310"]
    return route, parts, fault, layer("geology.json")


def wet_screen(cells):
    with np.load(cells, allow_pickle=False) as m:
        if str(m["crs"]) != "EPSG:3157":
            raise ValueError("Mesh must match the study projection")
        q = m["q"]
        mesh = Triangles(m["xy"], m["cells"], m["s"] < 0, m["s"] >= m["length"])
        counts = np.stack([mesh.route_mask(a) for a in m["active"]]).sum(axis=0)
        wet_ids = np.flatnonzero(counts > 0)
        wet = sh.polygons((m["origin"] + m["xy"])[m["cells"][wet_ids]])
        tree = sh.STRtree(wet)
        return q, counts, wet_ids, wet, tree


def domain_clearance(orient, cells):
    """Minimum to any triangle, including dry land. Independent of flood magnitude."""
    with np.load(cells, allow_pickle=False) as m:
        triangles = sh.polygons((m["origin"] + m["xy"])[m["cells"]])
    points = sh.points(orient.x_m, orient.y_m)
    near = sh.STRtree(triangles).nearest(points)
    return sh.distance(points, triangles[near]).min()


def spatial(frame, route, parts, water):
    frame = frame.copy()
    q, counts, wet_ids, wet, tree = water
    tx = Transformer.from_crs(26910, CRS, always_xy=True)
    x, y = tx.transform(frame.east_26910.to_numpy(), frame.north_26910.to_numpy(), errcheck=True)
    p = sh.points(x, y)
    frame["x_m"], frame["y_m"] = x, y
    frame["station_m"] = sh.line_locate_point(route, p)
    frame["to_channel_m"] = sh.distance(route, p)
    for k, part in parts.items():
        frame[f"to_zone{k:02d}_m"] = sh.distance(part, p)
    nearest = tree.nearest(p)
    frame["to_wet_m"] = sh.distance(p, wet[nearest])
    # Only report a cell and flow count where the actual observation falls.
    # A nearby wet cell is not a location match.
    match = sh.intersects(p, wet[nearest])
    frame["cell"] = np.where(match, wet_ids[nearest], -1)
    frame["wet_flows_n"] = np.where(match, counts[wet_ids[nearest]], 0)
    frame["flows_n"] = len(q)
    if "alternate_lon" in frame:
        use = frame.alternate_lon.notna() & frame.alternate_lat.notna()
        alt = Transformer.from_crs(4326, CRS, always_xy=True)
        coords = sh.points(
            *alt.transform(frame.alternate_lon[use], frame.alternate_lat[use], errcheck=True)
        )
        frame.loc[use, "coordinate_difference_m"] = sh.distance(p[use], coords)
        for k, seg in parts.items():
            frame.loc[use, f"alt_to_zone{k:02d}_m"] = sh.distance(seg, coords)
    return frame


def summaries(data, route, parts, fault, units):
    collars, sites, orient = [
        data[k] for k in ["drill_casing", "site_checks", "structure_readings"]
    ]
    bars = sites.loc[sites.kind.eq("No exposed bedrock reported")]
    samples = pd.read_csv(STUDY / "bed_evidence/channel_samples.csv", dtype={"sample_id": str})
    np.testing.assert_array_equal(bars.id, samples.sample_id)
    np.testing.assert_allclose(bars[["x_m", "y_m"]], samples[["x", "y"]], rtol=0, atol=1e-5)
    np.testing.assert_array_equal(samples.bedrock_exposed, "No")
    logs = data["fracture_intervals"].join(
        collars.set_index("id").casing_md_m, on="id", validate="m:1"
    )
    if not ((logs.from_md_m >= logs.casing_md_m) & (logs.to_md_m > logs.from_md_m)).all():
        raise ValueError("Check logged intervals against drill casing")
    if not (orient.angle_deg.between(0, 360) & orient.dip_deg.between(0, 90)).all():
        raise ValueError("Unresolved direction fields")
    rows = []
    for k, line in parts.items():
        key = f"to_zone{k:02d}_m"
        (unit,) = [v for v, poly in units if line.within(poly)]
        nearest = orient.loc[orient[key].idxmin()]
        close = collars.loc[np.isclose(collars[key], collars[key].min())]
        seen = bars.loc[bars[key].idxmin()]
        soil = sites.loc[(sites.aris == 39999) & (sites.source == "soils")]
        start = route.length * (k - 1) / 20
        end = start + line.length
        bars_here = bars.station_m.between(start, end, inclusive="left")
        rows.append(
            {
                "zone": k,
                "from_m": start,
                "to_m": end,
                "unit_id": unit["BEDROCK_UNIT_ID"],
                "unit": unit["GEOLOGY_UNIT_CODE"],
                "rock_type": unit["ROCK_TYPE_DESCRIPTION"],
                "fault_id": 41310,
                "fault_crossing_m": route.project(route.intersection(fault)),
                "to_fault_m": line.distance(fault),
                "nearest_orientation": nearest.id,
                "orientation_distance_m": nearest[key],
                "alternate_2021_min_m": orient[f"alt_to_zone{k:02d}_m"].min(),
                "nearest_collars": " / ".join(close.id),
                "collar_distance_m": close[key].min(),
                "soil_bedrock_parent_m": soil[key].min(),
                "stream_sites_n": int(bars_here.sum()),
                "nearest_stream_site": seen.id,
                "stream_site_distance_m": seen[key],
                "stream_site_exposed": "No",
            }
        )
    return pd.DataFrame(rows)


def export_map(data, parts, fault):
    tx = Transformer.from_crs(CRS, 4326, always_xy=True)
    out = []

    def add(g, attrs):
        out.append(
            {
                "type": "Feature",
                "geometry": mapping(
                    sh.transform(
                        g,
                        lambda p: np.column_stack(
                            tx.transform(p[:, 0].tolist(), p[:, 1].tolist(), errcheck=True)
                        ),
                    )
                ),
                "properties": attrs,
            }
        )

    for k, line in parts.items():
        add(line, {"category": "reporting line", "id": f"Zone {k:02d}", "source": "GoldFlow"})
    add(
        fault,
        {
            "category": "Regional thrust trace",
            "id": "41310",
            "source": "BCGS",
            "scope": "Regional compilation only",
        },
    )
    for table in ["site_checks", "drill_casing", "structure_readings"]:
        d = data[table]
        include = d[["to_zone08_m", "to_zone18_m"]].min(axis=1) <= 1000
        for row in json.loads(d.loc[include].to_json(orient="records")):
            add(sh.Point(row["x_m"], row["y_m"]), dict(category=table, **row))
    return (
        json.dumps({"type": "FeatureCollection", "features": out}, indent=2, allow_nan=False) + "\n"
    )


def read_archive():
    frames = {}
    for stem in ("drill_casing", "structure_readings", "site_checks", "fracture_intervals"):
        frame = pd.read_csv(HERE / (stem + ".csv"), dtype={"id": str})
        if "x_m" in frame:
            frame = frame.iloc[:, : frame.columns.get_loc("x_m")]
        frames[stem] = frame
    return frames


def build(data, cells):
    route, parts, fault, units = geometry()
    water = wet_screen(cells)
    frames = {
        k: spatial(d, route, parts, water) if "east_26910" in d else d for k, d in data.items()
    }
    frames["zone_evidence"] = summaries(frames, route, parts, fault, units)
    return frames, export_map(frames, parts, fault)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--archive", type=Path, help="Re-extract the original ARIS reports and spreadsheets"
    )
    ap.add_argument("--cells", type=Path, default=WATER, help="Check a different flow archive")
    ap.add_argument(
        "--output",
        type=Path,
        help="Write derived files to this directory. Default verifies existing files.",
    )
    args = ap.parse_args()
    src = from_archive(args.archive) if args.archive else read_archive()
    if args.output and args.output.resolve() == HERE and args.cells.resolve() != WATER:
        ap.error("Use a separate directory for alternative water grids")
    result, geo = build(src, args.cells)
    if args.output:
        args.output.mkdir(exist_ok=True, parents=True)
        for name, df in result.items():
            df.to_csv(args.output / (name + ".csv"), index=False)
        (args.output / "evidence.geojson").write_text(geo)
    else:
        for name, df in result.items():
            compare = pd.read_csv(
                HERE / (name + ".csv"), dtype={"id": str, "nearest_stream_site": str}
            )
            pd.testing.assert_frame_equal(
                df.reset_index(drop=True), compare, check_dtype=False, rtol=0, atol=1e-6
            )
        features = json.loads((HERE / "evidence.geojson").read_text())["features"]
        expected = json.loads(geo)["features"]
        if len(features) != len(expected):
            raise ValueError("Geographic inventory changed")
        for a, b in zip(features, expected, strict=True):
            if a["properties"]["id"] != b["properties"]["id"] or not shape(
                a["geometry"]
            ).equals_exact(shape(b["geometry"]), 1e-7):
                raise ValueError("Check geographical export")
    print({k: len(d) for k, d in result.items()})
    print(result["zone_evidence"].round(2).to_string(index=False))
    readings = result["structure_readings"]
    gap = domain_clearance(readings, args.cells)
    wet_gap = readings.to_wet_m.min()
    if gap > wet_gap + 1e-6:
        raise ValueError("Connected water falls outside the grid")
    print(f"Closest orientation to any cell {gap:.1f} m, to connected water {wet_gap:.1f} m")
    print("No active-bed aperture, free depth or shelter geometry is assigned by this screen.")


if __name__ == "__main__":
    main()
