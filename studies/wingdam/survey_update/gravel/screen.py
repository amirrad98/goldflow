"""Audit the survey sources and point-to-centreline distances. Offline by default."""

import argparse
import hashlib
import io
import json
import subprocess
import zipfile
from pathlib import Path

import numpy as np
import openpyxl
import pandas as pd
import shapely
from shapely.ops import substring

if __package__:
    from .prepare import HERE, STUDY, ZONES, geometry, project
else:
    from prepare import HERE, STUDY, ZONES, geometry, project


def verify(raw, download=False, reports=False):
    if download:
        raw.mkdir(parents=True, exist_ok=True)
    for source in json.loads((HERE / "sources.json").read_text())["sources"]:
        f = raw / source["file"]
        if not reports and f.suffix == ".pdf":
            continue
        if download and not f.exists():
            data = subprocess.check_output(
                [
                    "curl",
                    "-fsSL",
                    "--max-time",
                    "120",
                    "--max-filesize",
                    str(max(100_000, 2 * source["bytes"])),
                    source["url"],
                ]
            )
            f.write_bytes(data)
        if hashlib.sha256(f.read_bytes()).hexdigest() == source["sha256"]:
            continue
        if "feature_sha256" in source:
            # Allow differences in metadata, feature order and service timestamps.
            d = json.loads(f.read_text())
            features = sorted(
                json.dumps({k: row[k] for k in ["geometry", "properties"]}, sort_keys=True)
                for row in d["features"]
            )
            if (
                len(features) == d["numberMatched"] == source["count"]
                and hashlib.sha256("\n".join(features).encode()).hexdigest()
                == source["feature_sha256"]
            ):
                continue
        raise ValueError(f"Snapshot differs, please review {f}")


def points(raw):
    for file, field in [
        ("fiss_lc.json", "FISH_OBSERVATION_POINT_ID"),
        ("samples_lc.json", "STREAM_SAMPLE_SITE_ID"),
        ("rgs_wfs.json", "MASTER_ID"),
    ]:
        d = json.loads((raw / file).read_text())
        rows = d["features"]
        if d["crs"]["properties"]["name"].split(":")[-1] != "26910" or d["numberMatched"] != len(
            rows
        ):
            raise ValueError("Check CRS and feature counts")
        ids = [row["properties"][field] for row in rows]
        x, y = np.array([r["geometry"]["coordinates"] for r in rows]).T
        yield file, field, 26910, ids, x, y
    file = "cabin_study.csv"
    d = pd.read_csv(raw / file, encoding="utf-16", low_memory=False)
    d.columns = d.columns.str.split("/").str[0]
    # Six visits have zero longitude, including five with zero latitude.
    d = d[(d.Longitude < 0) & (d.Latitude > 0)]
    yield file, "SiteVisitID", 4326, d.SiteVisitID, d.Longitude, d.Latitude
    file = "aris40923Z.zip"
    with zipfile.ZipFile(raw / file) as z:
        d = pd.read_excel(io.BytesIO(z.read("Complete Stream Sediments 2022.xlsx")))
    for epsg, x, y in [(26910, d.Easting, d.Northing), (4326, d.x, d.y)]:
        valid = x.notna() & y.notna()
        yield file, "Sample Number", epsg, d.loc[valid, "Sample Number"], x[valid], y[valid]
    for number, ext in [
        (51945, "xlsx"),
        (62261, "xlsm"),
        (62277, "xlsm"),
        (64663, "xlsm"),
        (64679, "xlsm"),
    ]:
        file = f"eco{number}_0.{ext}"
        wb = openpyxl.load_workbook(raw / file, read_only=True, data_only=True)
        sheet = wb["Step 1 (Ref. and Loc. Info)"]
        rows = sheet.iter_rows(min_row=33, values_only=True)
        data = [(r[0], r[12], r[13]) for r in rows if r[11] == 10 and r[12] and r[13]]
        wb.close()
        ids, x, y = zip(*data, strict=True)
        yield file, "REFERENCE NUMBER", 26910, ids, x, y


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw", type=Path, default=STUDY / "tmp/new_gravel")
    p.add_argument("--output", type=Path, default=HERE)
    p.add_argument("--download", action="store_true", help="Cache missing data files with curl")
    p.add_argument("--reports", action="store_true", help="Also check the field and context PDFs")
    args = p.parse_args()
    verify(args.raw, args.download, args.reports)
    _, line, width = geometry()
    lines = {"line": line}
    for z in ZONES:
        lines[f"zone{z:02d}"] = substring(line, (z - 1) * line.length / 20, z * line.length / 20)
    rows = []
    for file, field, epsg, ids, x, y in points(args.raw):
        pts = project(epsg, list(x), list(y))
        row = {
            "file": file,
            "input_epsg": epsg,
            "identifier": field,
            "coordinates": len(ids),
            "in_width": int(shapely.intersects(width, pts).sum()),
        }
        for label, segment in lines.items():
            d = shapely.distance(pts, segment)
            if not np.isfinite(d).all():
                raise ValueError("Check distance calculation")
            idx = int(np.argmin(d))
            row[label + "_nearest_id"] = np.asarray(ids)[idx]
            row[label + "_distance_m"] = d[idx]
        rows.append(row)
    summary = pd.DataFrame(rows)
    args.output.mkdir(parents=True, exist_ok=True)
    summary.to_csv(args.output / "coverage.csv", index=False, float_format="%.3f")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
