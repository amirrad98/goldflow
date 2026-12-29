"""Screen bathymetry, water levels, bridge layers and independent survey footprints."""

import argparse
import hashlib
import json
import subprocess
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import shapely as sh
from shapely.ops import substring

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[1]
CACHE = STUDY / "tmp/fielddata"
CRS = 3157
QUERIES = json.loads((HERE / "queries.json").read_text())


def fetch():
    CACHE.mkdir(exist_ok=True, parents=True)
    for name, url in QUERIES.items():
        file = CACHE / name
        if not file.exists():
            dest = file.with_suffix(file.suffix + ".part")
            subprocess.run(
                ["curl", "-fsSL", "--max-time", "120", "--retry", "2", url, "-o", str(dest)],
                check=True,
            )
            dest.replace(file)


def route_and_zones():
    d = pd.read_csv(STUDY / "derived/network.csv")
    line = sh.LineString([*zip(d.x0, d.y0, strict=True), (d.x1.iloc[-1], d.y1.iloc[-1])])
    np.testing.assert_allclose(d.station_end_m.iloc[-1], line.length, atol=1e-6)
    zones = {z: substring(line, (z - 1) / 20, z / 20, normalized=True) for z in (8, 18)}
    return line, zones


def scan():
    route, zones = route_and_zones()
    screening, crossings = [], []
    for name, url in QUERIES.items():
        path = CACHE / name
        b = path.read_bytes()
        row = {"file": name, "sha256": hashlib.sha256(b).hexdigest(), "bytes": len(b)}
        screening.append(row)
        if name == "level.html":
            if b"No Data Available" not in b or b"LIGHTNING CREEK AT WINGDAM (08KE004)" not in b:
                raise ValueError("Review WSC water level series")
            row.update(listed=0, nearest="Station has no archived daily water level")
        if name.endswith(".json"):
            d = json.loads(b)
            if "error" in d:
                raise ValueError(f"Failed query {url}")
            if "features" not in d:
                continue
            n = len(d["features"])
            if n != int(d.get("totalFeatures", n)) or d.get("exceededTransferLimit", False):
                raise ValueError(f"Truncated query {url}")
            row["listed"] = n
            if not n:
                continue
            g = gpd.read_file(path)
            if g.crs.to_epsg() != CRS:
                raise ValueError("Need projected metres")
            row.update(describe(g, route, zones))
            if name.startswith(("DRA", "TRIM")):
                for _, feature in g[g.intersects(route)].iterrows():
                    p = route.intersection(feature.geometry)
                    if p.geom_type != "Point":
                        raise ValueError("Ambiguous crossing")
                    if name.startswith("TRIM") and feature.FCODE != "DD93250000":
                        raise ValueError("Check feature code")
                    source = ""
                    if feature.get("ASRC_YEAR", 0) > 0:
                        source = f"{int(feature.ASRC_YEAR):04}-{int(feature.ASRC_MNTH):02}-{int(feature.ASRC_DAY):02}"
                    crossings.append(
                        {
                            "feature": feature.id,
                            "kind": feature.get("FCODE", "Road"),
                            "source_date": source,
                            "station_m": route.project(p),
                            "e_m": p.x,
                            "n_m": p.y,
                        }
                    )
        if name.endswith(".zip"):
            g = gpd.read_file("zip://" + str(path))
            row["listed"] = len(g)
            if g.crs.to_epsg() != 4326 or not g.geom_type.eq("Polygon").all():
                raise ValueError("Review hydrographic footprint CRS and geometry")
            # All tiles in a wide geographic window. Avoid projecting distant Canadian
            # grid sheets across the opposite meridian in UTM.
            local = g.cx[-128:-117, 49:57].to_crs(CRS)
            row.update(describe(local, route, zones))
            row["regional"] = len(local)
    archive = json.loads((STUDY / "sources.json").read_text())
    for entry in archive["sources"]:
        if entry.get("file") not in ("08KE004.geojson", "extent.geojson"):
            continue
        path = STUDY / "raw" / entry["file"]
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if digest != entry["sha256"]:
            raise ValueError("Check archived source " + entry["file"])
        row = {"file": entry["file"], "sha256": digest, "bytes": path.stat().st_size}
        if entry["file"] == "extent.geojson":
            g = gpd.read_file(path).to_crs(CRS)
            row.update(describe(g, route, zones))
            row.update(listed=len(g), nearest="BC Riverine Floodplain 2019")
        else:
            d = pd.DataFrame([x["properties"] for x in json.loads(path.read_text())["features"]])
            if len(d) != 337 or d.LEVEL.notna().any() or d.DISCHARGE.isna().any():
                raise ValueError("Check hydrometric observations")
            row.update(listed=len(d), nearest="337 daily flows, zero corresponding levels")
        screening.append(row)
    assert len(screening) == len(QUERIES) + 2
    pd.DataFrame(screening).to_csv(HERE / "coverage.csv", index=False, float_format="%.6f")
    crossings = pd.DataFrame(crossings).sort_values("station_m")
    assert len(crossings) == 4
    np.testing.assert_allclose(crossings.station_m[::2], crossings.station_m[1::2], atol=0.1)
    crossings.to_csv(HERE / "crossings.csv", index=False, float_format="%.6f")


def describe(g, route, zones):
    nearest = g.loc[g.distance(route).idxmin()]
    attrs = ["OBJNAM", "GAZETTED_NAME", "SITE_NAME", "id"]
    tag = next((str(nearest[x]) for x in attrs if x in g), "")
    return {
        "nearest": tag,
        "intersects_channel": g.intersects(route).sum(),
        "zone08_m": g.distance(zones[8]).min(),
        "zone18_m": g.distance(zones[18]).min(),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", action="store_true", help="Download missing catalogue responses")
    if p.parse_args().fetch:
        fetch()
    scan()
