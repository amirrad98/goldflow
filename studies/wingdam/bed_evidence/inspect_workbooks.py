"""Inventory coordinate-bearing spreadsheet rows in local Wingdam assessment archives."""

import argparse
import hashlib
import io
import subprocess
import zipfile

import openpyxl
import pandas as pd
import shapely
from channel_samples import HERE, RAW, geometry, project

ADDITIONAL = HERE.parent / "tmp" / "evidence" / "aris40923Z.zip"
URL = "https://apps.nrs.gov.bc.ca/pub/aris/Report/40923Z.zip/"
CHECKSUM = "85075d8691a39ee4974dd4496bb1d069dcfc8b8d2764ade6e37a1d6d3820c9f5"


def inspect():
    _, line, width = geometry()
    inventory = []
    for report in [39999, 40787, 40923, 42501, 42607]:
        path = ADDITIONAL if report == 40923 else RAW / f"aris{report}Z.zip"
        with zipfile.ZipFile(path) as z:
            for name in z.namelist():
                if not name.lower().endswith(".xlsx"):
                    continue
                book = openpyxl.load_workbook(
                    io.BytesIO(z.read(name)), read_only=True, data_only=True
                )
                for sheet in book:
                    rows = sheet.iter_rows(min_row=2 if "Appendix" in name else 1, values_only=True)
                    headers = next(rows)
                    cols = next(
                        (
                            (i, i + 1)
                            for i, k in enumerate(headers)
                            if k in ["Easting", "East", "e_utm", "E (UTM)"]
                        ),
                        None,
                    )
                    summary = {
                        "aris": report,
                        "workbook": name,
                        "sheet": sheet.title,
                        "has_bedrock_exposed_field": "Bedrock Exposed" in headers,
                    }
                    if cols:
                        coords = pd.DataFrame(
                            [(row[cols[0]], row[cols[1]]) for row in rows], columns=["e", "n"]
                        )
                        xy = coords.apply(pd.to_numeric, errors="coerce").dropna()
                        points = project(26910, xy.e, xy.n)
                        inside = shapely.intersects(points, width)
                        summary.update(
                            xy_rows=len(points),
                            intersections=int(inside.sum()),
                            nearest_line_m=float(shapely.distance(points, line).min()),
                        )
                    inventory.append(summary)
    return pd.DataFrame(inventory)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=str, default=HERE.parent / "tmp" / "evidence" / "workbooks.csv"
    )
    parser.add_argument(
        "--download", action="store_true", help="Fetch supplemental ARIS 40923 attachment"
    )
    args = parser.parse_args()
    if args.download:
        data = subprocess.check_output(
            ["curl", "-fsSL", "--max-time", "30", "--max-filesize", "1000000", URL]
        )
        if hashlib.sha256(data).hexdigest() != CHECKSUM:
            raise ValueError("Archive changed, review 40923")
        ADDITIONAL.parent.mkdir(parents=True, exist_ok=True)
        ADDITIONAL.write_bytes(data)
    inspect().to_csv(args.output, index=False, float_format="%.2f")
