"""Audit other public mapped evidence at the modelled channel. No inferred exposure."""

import argparse
import hashlib
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import pyogrio
from pyproj import Transformer
from shapely import LineString, transform, unary_union
from shapely.geometry import shape

HERE = Path(__file__).resolve().parent
CACHE = HERE.parent / "tmp" / "evidence" / "coverage"
LAYERS = {
    "WHSE_FISH": """PSCIS_ASSESSMENT_SVW PSCIS_DESIGN_PROPOSAL_SVW PSCIS_HABITAT_CONFIRMATION_SVW PSCIS_REMEDIATION_SVW
FISS_OBSTACLES_PNT_SP FISS_FISH_OBSRVTN_PNT_SP WDIC_AQUATIC_FEATURE_POINT_SVW ACAT_REPORT_POINT_PUB_SVW""",
    "WHSE_FOREST_TENURE": "RRI_BRIDGES_MAJOR_CULVERTS_SP",
    "WHSE_TERRESTRIAL_ECOLOGY": "STE_TER_INVENTORY_POLYS_SVW STE_TER_BIOTERRAIN_POLYS_SVW STE_TER_STABILITY_POLYS_SVW",
    "WHSE_MINERAL_TENURE": "GEOL_REG_GEOCHMCL_SURV_PNT_SP",
    "WHSE_BASEMAPPING": """FWA_OBSTRUCTIONS_SP TRIM_WATER_LINES TRIM_WATER_POINTS TRIM_SURFACE_LINES TRIM_SURFACE_POINTS TRIM_LAND_COVER_POINTS TRIM_LAND_COVER_LINES TRIM_EBM_LANDFORMS TRIM_EBM_HYDRONAVBARRIERS TRIM_EBM_HYDRORELATEDFEATURES""",
}
BBOX = "568700,5876850,570390,5879350"
URLS = {
    layer: "https://openmaps.gov.bc.ca/geo/pub/wfs?service=WFS&version=1.0.0&request=GetFeature&typeName=pub:"
    + schema
    + "."
    + layer
    + "&srsName=EPSG:26910&bbox="
    + BBOX
    + ",EPSG:26910&outputFormat=application/json&maxFeatures=1000"
    for schema, names in LAYERS.items()
    for layer in names.split()
}

BEDROCK = (
    "https://cmscontent.nrs.gov.bc.ca/geoscience/PublicationCatalogue/GeoFile/BCGS_GF2021-13.zip"
)
ROCK_FILE = CACHE.parent / "gf.zip"
ROCK_HASH = "07da5fb4c4a75c8ad0dca1598a70a210a8b8cd4df1c8fa4b528c6b049aec0759"


def fetch(layer):
    file = CACHE / (layer + ".json")
    if file.exists():
        return
    try:
        data = subprocess.check_output(
            ["curl", "-fsSL", "--max-time", "35", "--max-filesize", "2000000", URLS[layer]]
        )
        parsed = json.loads(data)
        if parsed["numberMatched"] != len(parsed["features"]):
            raise ValueError("Truncated")
        file.write_bytes(data)
        print(layer, len(parsed["features"]), len(data), flush=True)
    except (subprocess.CalledProcessError, ValueError, KeyError) as e:
        print(layer, str(e), flush=True)


def audit():
    n = pd.read_csv(HERE.parent / "derived" / "network.csv")
    route = LineString([*zip(n.x0, n.y0, strict=True), (n.x1.iloc[-1], n.y1.iloc[-1])])
    width = unary_union(
        [LineString([(r.x0, r.y0), (r.x1, r.y1)]).buffer(r.width_m / 2) for r in n.itertuples()]
    )
    project = Transformer.from_crs(26910, 3157, always_xy=True).transform
    rows = []
    maps = []
    for layer, url in URLS.items():
        data = (CACHE / (layer + ".json")).read_bytes()
        collection = json.loads(data)
        assert not collection["features"] or collection["crs"]["properties"]["name"].endswith(
            "::26910"
        )
        features = collection["features"]
        assert collection["numberMatched"] == len(features)
        geometries = [transform(shape(f["geometry"]), project, interleaved=False) for f in features]
        for f, g in zip(features, geometries, strict=True):
            if layer.startswith("STE_TER_") and g.intersects(width):
                attrs = f["properties"]
                maps.append(
                    {
                        **{
                            k: attrs[k]
                            for k in (
                                "PROJECT_NAME",
                                "PROJECT_MAP_SCALE",
                                "PROJECT_POLYGON_IDENTIFIER",
                                "TERRAIN_POLYGON_LBL",
                                "DOMINANT_SURFICIAL_MATERIAL",
                            )
                        },
                        "layer": layer,
                        "centerline_length_m": g.intersection(route).length,
                    }
                )
        codes = sorted(
            {
                f["properties"]["FCODE"]
                for f, g in zip(features, geometries, strict=True)
                if "FCODE" in f["properties"] and g.intersects(width)
            }
        )
        rows.append(
            {
                "layer": layer,
                "intersecting_trim_codes": " ".join(codes),
                "count": len(features),
                "intersects_width": sum(g.intersects(width) for g in geometries),
                "nearest_line_m": min((g.distance(route) for g in geometries), default=None),
                "timestamp": collection["timeStamp"],
                "sha256": hashlib.sha256(data).hexdigest(),
                "query": url,
            }
        )
    if hashlib.sha256(ROCK_FILE.read_bytes()).hexdigest() != ROCK_HASH:
        raise ValueError("Check changed BCGS GeoFile 2021-13 archive")
    path = "/vsizip/" + str(ROCK_FILE) + "/BCGS_GF2021_13.gdb"
    for layer in ["area_location", "point_location"]:
        # The OpenFileGDB driver drops measure values. This comparison uses XY only.
        df = pyogrio.read_dataframe(path, layer=layer, bbox=(-122.10, 53.00, -121.80, 53.10))
        if df.crs.to_epsg() != 4269:
            raise ValueError("Expected NAD83 geographic coordinates")
        df = df.to_crs(3157)
        for category in ["surface", "subsurface"] if layer == "point_location" else ["all"]:
            group = df[df.category == category] if category != "all" else df
            rows.append(
                {
                    "layer": layer + "_" + category,
                    "count": len(group),
                    "intersects_width": group.geometry.intersects(width).sum(),
                    "nearest_line_m": group.geometry.distance(route).min(),
                    "sha256": ROCK_HASH,
                    "query": BEDROCK,
                }
            )
    return pd.DataFrame(rows), pd.DataFrame(maps)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--output", type=Path, default=CACHE / "coverage.csv")
    args = parser.parse_args()
    if args.download:
        CACHE.mkdir(parents=True, exist_ok=True)
        with ThreadPoolExecutor(max_workers=3) as pool:
            list(pool.map(fetch, URLS))
        if not ROCK_FILE.exists():
            data = subprocess.check_output(
                ["curl", "-fsSL", "--max-time", "90", "--max-filesize", "11000000", BEDROCK]
            )
            if hashlib.sha256(data).hexdigest() != ROCK_HASH:
                raise ValueError("Changed BCGS GeoFile archive")
            ROCK_FILE.write_bytes(data)
    coverage, maps = audit()
    coverage.to_csv(args.output, index=False, float_format="%.2f")
    maps.to_csv(
        args.output.with_name("terrain_intersections.csv"), index=False, float_format="%.2f"
    )
