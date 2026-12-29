"""Check section metrics offline or recompute them from the provincial TRIM service."""

import argparse
import hashlib
import json
from datetime import date
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd
from pyproj import Transformer
from shapely import LineString

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[1]
SOURCE = json.loads((HERE / "source.json").read_text())
TABLE = HERE / "sections.csv"
SIDES = {"GA90000110": "left", "GA90000120": "right"}
FIELDS = ("zone", "section", "station_m", "x_m", "y_m", "ux", "uy", "x0_m", "y0_m", "x1_m", "y1_m")


def read_banks(payload):
    """Check the source response in memory. Do not export provider geometry."""
    data = json.loads(payload)
    if not (
        data["numberMatched"]
        == data["numberReturned"]
        == len(data["features"])
        == SOURCE["feature_count"]
        and data["crs"]["properties"]["name"] == "urn:ogc:def:crs:EPSG::26910"
    ):
        raise ValueError("Check the response extent, pagination and projection")
    for key in ("timeStamp", "links"):
        data.pop(key, None)
    data["features"].sort(key=lambda v: v["properties"]["SOURCE_ID"])
    normalized = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if hashlib.sha256(normalized).hexdigest() != SOURCE["canonical_sha256"]:
        raise ValueError(
            "Source data changed. Inspect the new revision before comparing bank marks."
        )
    project = Transformer.from_crs(SOURCE["source_crs"], SOURCE["analysis_crs"], always_xy=True)
    banks = []
    for feature in data["features"]:
        p = feature["properties"]
        if p["FCODE"] in SIDES:
            xy = np.asarray(feature["geometry"]["coordinates"])
            x, y = project.transform(*xy.T, errcheck=True)
            banks.append((p, LineString(np.column_stack((x, y)))))
    return banks


def transects():
    """Replicate the 12 equal subsections used by the study's optical comparisons."""
    n = pd.read_csv(STUDY / "derived/network.csv")
    route = LineString([*zip(n.x0, n.y0, strict=True), (n.x1.iloc[-1], n.y1.iloc[-1])])

    def xy(s):
        return np.asarray(route.interpolate(s).coords[0])

    for zone in (8, 18):
        for section in range(1, 13):
            s = (zone - 1 + (section - 0.5) / 12) / 20 * route.length
            center = xy(s)
            tangent = xy(s + 15) - xy(s - 15)
            unit = tangent[::-1] * [-1, 1] / np.linalg.norm(tangent)
            points = [
                zone,
                section,
                s,
                *center,
                *unit,
                *(center - 70 * unit),
                *(center + 70 * unit),
            ]
            yield dict(zip(FIELDS, points, strict=True))


def measure(row, banks):
    center = np.array([row["x_m"], row["y_m"]])
    unit = np.array([row["ux"], row["uy"]])
    section = LineString([center - 70 * unit, center + 70 * unit])
    offsets = {}
    ids = {}
    for p, bank in banks:
        hit = section.intersection(bank)
        if hit.is_empty:
            continue
        side = SIDES[p["FCODE"]]
        if side in offsets or hit.geom_type != "Point":
            raise ValueError(f"Ambiguous bank intersection at station {row['station_m']}")
        src = date(p["ASRC_YEAR"], p["ASRC_MNTH"], p["ASRC_DAY"])
        added = date(p["ADMIT_YEAR"], p["ADMIT_MNTH"], p["ADMIT_DAY"])
        if (p["X_CAPTURE"], src.isoformat(), added.isoformat()) != (
            "photogrammetric",
            SOURCE["source_date"],
            SOURCE["admission_date"],
        ):
            raise ValueError("Unexpected mapping method or epoch")
        offsets[side] = (np.array(hit.coords[0]) - center) @ unit
        ids[side] = p["SOURCE_ID"]
    if len(offsets) != 2 or offsets["left"] <= offsets["right"]:
        raise ValueError(f"Check bank identity at station {row['station_m']}")
    right, left = offsets["right"], offsets["left"]
    return {
        **row,
        "bank_span_m": round(left - right, 1),
        "midpoint_offset_m": round((left + right) / 2, 1),
        "contains_axis": right <= 0 <= left,
        "right_id": ids["right"],
        "left_id": ids["left"],
        "source_date": SOURCE["source_date"],
    }


def validate(table):
    reference = pd.DataFrame(transects())
    np.testing.assert_allclose(table[list(FIELDS)], reference, atol=1e-6, rtol=0)
    optical = pd.read_csv(HERE.parent / "rock/technical.csv")
    overlap = table[table.section >= 7]
    np.testing.assert_allclose(overlap[list(FIELDS)], optical[list(FIELDS)], atol=1e-6, rtol=0)
    np.testing.assert_array_equal(table.source_date, SOURCE["source_date"])
    np.testing.assert_array_equal(
        table.contains_axis, abs(table.midpoint_offset_m) <= table.bank_span_m / 2
    )
    if table.isna().any().any() or not table.bank_span_m.between(0, 140, inclusive="neither").all():
        raise ValueError("Incomplete or invalid section table")
    if len(set(table.left_id) | set(table.right_id)) != 7:
        raise ValueError("Check the source feature IDs")
    print(
        table.groupby("zone")
        .agg(
            sections=("section", "size"),
            min_span_m=("bank_span_m", "min"),
            median_span_m=("bank_span_m", "median"),
            max_span_m=("bank_span_m", "max"),
            axes_inside=("contains_axis", "sum"),
        )
        .to_string()
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--download", action="store_true", help="Verify the live WFS in memory")
    group.add_argument("--source", type=Path, help="Verify a local unmodified WFS response")
    parser.add_argument("--write", action="store_true", help="Rebuild derived section metrics")
    args = parser.parse_args()
    if args.write and not (args.download or args.source):
        parser.error("Rebuilding the measurements needs either --download or --source")
    if args.download or args.source:
        if args.download:
            with urlopen(SOURCE["url"], timeout=40) as response:
                payload = response.read()
        else:
            payload = args.source.read_bytes()
        banks = read_banks(payload)
        fresh = pd.DataFrame(measure(row, banks) for row in transects())
        validate(fresh)
        if args.write:
            fresh.to_csv(TABLE, index=False, float_format="%.9f")
        pd.testing.assert_frame_equal(pd.read_csv(TABLE), fresh, atol=1e-6, rtol=0)
        print("All section metrics match the source.")
    else:
        validate(pd.read_csv(TABLE))
        print(
            "Offline geometry and internal checks passed. Use --download for source verification."
        )


if __name__ == "__main__":
    main()
