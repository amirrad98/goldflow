"""Check the two nearby Lightning Creek sites and screen surface geology against the model."""

import argparse
import hashlib
import json
import subprocess
from pathlib import Path

import pandas as pd
from pyproj import Transformer
from shapely import transform, unary_union
from shapely.geometry import LineString, Point, shape

HERE = Path(__file__).resolve().parent
DERIVED = HERE.parent / "derived"
CACHE = HERE.parent / "tmp" / "evidence"
WFS = "https://openmaps.gov.bc.ca/geo/pub/wfs?service=WFS&version=1.0.0&request=GetFeature&typeName=pub"
URLS = {
    "fish_wfs.json": WFS
    + "%3AWHSE_FISH.FISS_STREAM_SAMPLE_SITES_SP&outputFormat=application%2Fjson&srsName=EPSG%3A4326&bbox=-122.10,53.00,-121.80,53.11,EPSG%3A4326",
    "fish_meta.json": "https://catalogue.data.gov.bc.ca/api/3/action/package_show?id=e616864b-8991-42d1-a2f9-4d4402c32be8",
    "fwa_upstream.json": WFS
    + ":WHSE_BASEMAPPING.FWA_STREAM_NETWORKS_SP&srsName=EPSG:26910&bbox=569500,5878800,580500,5882000,EPSG:26910&outputFormat=application/json&maxFeatures=3000",
}
FIELDS = [
    "STREAM_SAMPLE_SITE_ID",
    "GAZETTED_NAME",
    "SURVEY_DATE",
    "WBODY_ID",
    "SITE_NUMBER",
    "REACH_NUMBER",
    "DOMINANT_BED_MATERIAL",
    "SUB_DOMINANT_BED_MATERIAL",
    "DOMINANT_SIZE",
    "LARGEST_MOVEABLE_PARTICLE_SIZE",
    "BED_MORPHOLOGY",
    "SURVEYED_LENGTH",
    "CHANNEL_WIDTH",
    "WETTED_WIDTH",
    "GRADIENT",
    "POOL_DEPTH",
    "DISCHARGE_STAGE",
    "LARGE_WOODY_DEBRIS_AMOUNT",
    "LARGE_WOODY_DEBRIS_DSTRBTN",
    "SOURCE_REF",
    "DATA_SOURCE",
]


def extract() -> tuple[pd.DataFrame, pd.DataFrame]:
    n = pd.read_csv(DERIVED / "network.csv")
    line = LineString([*zip(n.x0, n.y0, strict=True), (n.x1.iloc[-1], n.y1.iloc[-1])])
    footprint = unary_union(
        [LineString([(r.x0, r.y0), (r.x1, r.y1)]).buffer(r.width_m / 2) for r in n.itertuples()]
    )
    local = []
    for name, key in [("collars", "id"), ("field_stations_2023", "stat_num")]:
        table = pd.read_csv(DERIVED / f"{name}.csv")
        for _, r in table.iterrows():
            p = Point(r.x, r.y)
            local.append(
                {
                    "id": r[key],
                    "source": int(r.source) if key == "id" else 42607,
                    "interpretation": r.get("interpretation", r.get("exposure")),
                    "station_m": line.project(p),
                    "distance_to_line_m": line.distance(p),
                    "distance_to_width_buffer_m": footprint.distance(p),
                    "intersects_buffer": footprint.intersects(p),
                }
            )

    sites = json.loads((CACHE / "fish_wfs.json").read_bytes())
    atlas = json.loads((CACHE / "fwa_upstream.json").read_bytes())
    meta = json.loads((CACHE / "fish_meta.json").read_bytes())["result"]
    cols = {c["column_name"]: c["column_comments"] for c in meta["resources"][0]["details"]}
    if "95%" not in cols["DOMINANT_SIZE"] or any(
        "centimeters" not in cols[k] for k in ("DOMINANT_SIZE", "LARGEST_MOVEABLE_PARTICLE_SIZE")
    ):
        raise ValueError("Check survey size definitions in BC catalogue")
    for layer, crs in [(sites, "4326"), (atlas, "26910")]:
        if layer["numberMatched"] != len(layer["features"]) or not layer["crs"]["properties"][
            "name"
        ].endswith("::" + crs):
            raise ValueError("Truncated WFS or changed CRS")
    project = Transformer.from_crs(4326, 3157, always_xy=True).transform
    project_line = Transformer.from_crs(26910, 3157, always_xy=True).transform
    stream = [
        (
            transform(shape(f["geometry"]), project_line, interleaved=False, include_z=True),
            f["properties"],
        )
        for f in atlas["features"]
        if f["properties"]["BLUE_LINE_KEY"] == 356362152
    ]
    rows = []
    for f in sites["features"]:
        p = f["properties"]
        lon, lat = f["geometry"]["coordinates"]
        point = Point(*project(lon, lat, errcheck=True))
        if point.intersects(footprint):
            raise ValueError("Review new in-channel survey")
        if p["WBODY_ID"] != 11215 or p["GAZETTED_NAME"] != "LIGHTNING CREEK":
            continue
        segment, feature = min(stream, key=lambda item: item[0].distance(point))
        rows.append(
            {
                **{k: p[k] for k in FIELDS},
                "longitude": lon,
                "latitude": lat,
                "x": point.x,
                "y": point.y,
                "crs": "EPSG:3157",
                "distance_to_line_m": line.distance(point),
                "station_m": line.project(point),
                "fwa_segment": feature["LINEAR_FEATURE_ID"],
                "distance_to_fwa_m": segment.distance(point),
                "d95_m": p["DOMINANT_SIZE"] / 100,
                "largest_moveable_m": p["LARGEST_MOVEABLE_PARTICLE_SIZE"] / 100,
            }
        )
    df = pd.DataFrame(rows).sort_values("STREAM_SAMPLE_SITE_ID")
    if df.STREAM_SAMPLE_SITE_ID.tolist() != [58615, 58617]:
        raise ValueError("Check changed mainstem evidence")
    return df, pd.DataFrame(local)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--download", action="store_true", help="Fetch the three small source responses to scratch"
    )
    parser.add_argument("--output", type=Path, default=CACHE / "check")
    args = parser.parse_args()
    if args.download:
        CACHE.mkdir(parents=True, exist_ok=True)
        for filename, url in URLS.items():
            data = subprocess.check_output(
                ["curl", "-fsSL", "--max-time", "90", "--max-filesize", "5000000", url]
            )
            json.loads(data)
            (CACHE / filename).write_bytes(data)
    surveys, screen = extract()
    args.output.mkdir(parents=True, exist_ok=True)
    surveys.to_csv(args.output / "surveys.csv", index=False, float_format="%.8f")
    screen.to_csv(args.output / "distances.csv", index=False, float_format="%.2f")
    sources = {
        name: {"url": url, "sha256": hashlib.sha256((CACHE / name).read_bytes()).hexdigest()}
        for name, url in URLS.items()
    }
    (args.output / "sources.json").write_text(json.dumps(sources, indent=2) + "\n")
