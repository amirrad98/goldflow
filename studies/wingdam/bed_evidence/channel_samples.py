"""Screen ARIS stream-site field descriptions against the model and BC atlas. Omit assays."""

import io
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import shapely
from pyproj import Transformer
from shapely.geometry import shape

HERE = Path(__file__).resolve().parent
DERIVED = HERE.parent / "derived"
RAW = HERE.parent / "raw"
STREAM = "Spreadsheets/Stream Samples Assay Complete 2021.xlsx"
# Source values preserved with column aliases. Workbook x/y are geographic, not UTM.
FIELDS = {
    "Sample Number": "sample_id",
    "ObjectID": "object_id",
    "Date / Time": "date_time",
    "Stream Class": "stream_class",
    "Site Type": "site_type",
    "Bedrock Exposed": "bedrock_exposed",
    "Boulders Present": "boulders_present",
    "Cobbles (%)": "cobble_pct",
    "Pebbles (%)": "pebble_pct",
    "Sand (%)": "sand_pct",
    "Silt and Clay (%)": "silt_clay_pct",
    "Organics (%)": "organics_pct",
    "Contamination": "contamination",
    "Stream Width": "stream_width_raw",
    "East": "east_raw",
    "North": "north_raw",
    "x": "longitude_raw",
    "y": "latitude_raw",
}


def geometry():
    n = pd.read_csv(DERIVED / "network.csv")
    line = shapely.LineString([*zip(n.x0, n.y0, strict=True), (n.x1.iloc[-1], n.y1.iloc[-1])])
    width = shapely.unary_union(
        [
            shapely.LineString([(r.x0, r.y0), (r.x1, r.y1)]).buffer(r.width_m / 2)
            for r in n.itertuples()
        ]
    )
    return n, line, width


def project(epsg, e, n):
    return shapely.points(
        *Transformer.from_crs(epsg, 3157, always_xy=True).transform(e, n, errcheck=True)
    )


def extract():
    n, line, width = geometry()
    atlas = json.loads((DERIVED / "fwa.json").read_text())
    assert atlas["crs"] == "EPSG:3157"
    with zipfile.ZipFile(RAW / "aris40787Z.zip") as z:
        source = pd.read_excel(
            io.BytesIO(z.read(STREAM)), sheet_name="survey_0", usecols=list(FIELDS)
        )
    df = source.rename(columns=FIELDS)[list(FIELDS.values())].copy()
    assert len(df) == 173
    df["excel_row"] = df.index + 2
    points = project(26910, df.east_raw, df.north_raw)
    alt = project(4326, df.longitude_raw, df.latitude_raw)
    df["x"] = shapely.get_x(points)
    df["y"] = shapely.get_y(points)
    df["crs"] = "EPSG:3157"
    df["station_m"] = shapely.line_locate_point(line, points)
    df["reach"] = np.minimum(
        np.searchsorted(n.station_end_m, df.station_m, side="right"), len(n) - 1
    )
    df["distance_to_line_m"] = shapely.distance(points, line)
    df["inside_width"] = shapely.intersects(points, width)
    df["alternate_station_m"] = shapely.line_locate_point(line, alt)
    df["alternate_distance_m"] = shapely.distance(alt, line)
    df["alternate_inside_width"] = shapely.intersects(alt, width)
    df["coordinate_difference_m"] = shapely.distance(points, alt)
    kept = df.inside_width & df.stream_class.eq("Primary")
    assert not (df.alternate_inside_width & ~kept).any()
    assert not (df.inside_width & ~kept).any()
    exposed = df.bedrock_exposed.eq("Yes")
    print(
        "Nearest explicit exposure",
        df[exposed].nsmallest(1, "distance_to_line_m")[
            ["sample_id", "stream_class", "distance_to_line_m"]
        ],
    )
    for i in df[kept].index:
        f = min(atlas["features"], key=lambda f: shape(f["geometry"]).distance(points[i]))
        assert f["properties"]["BLUE_LINE_KEY"] == 356362152
        df.loc[i, "fwa_id"] = str(f["properties"]["LINEAR_FEATURE_ID"])
        df.loc[i, "distance_to_fwa_m"] = shape(f["geometry"]).distance(points[i])
    result = df[kept].sort_values("station_m")
    assert result.sample_id.tolist() == [48298, 59503, 59504, 59505, 59506, 59507]
    assert result.bedrock_exposed.eq("No").all()
    assert result.filter(regex="_pct$").sum(axis=1, min_count=5).eq(100).all()
    assert result.alternate_inside_width.sum() == 5
    return result


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE.parent / "tmp" / "evidence")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    extract().to_csv(args.output / "channel_samples.csv", index=False)
