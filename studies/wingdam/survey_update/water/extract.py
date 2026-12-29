"""Rebuild small provincial water and habitat extracts without relocating observations."""

import argparse
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

import numpy as np
import pandas as pd
import shapely
from pyproj import Transformer
from shapely.geometry import LineString, shape
from shapely.ops import substring

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[1]
ARCHIVE = STUDY / "tmp/new_water"
SOURCES = json.loads((HERE / "sources.json").read_text())
CRS = "EPSG:3157"
PROJECT = Transformer.from_crs(4326, CRS, always_xy=True).transform
ZONES = (8, 18)
EMDS = ("E207587", "E213284", "E214328", "E214329")
METRICS = {
    "TSS": ("Residue: Non-filterable (TSS) (fl. conc.)", "mg/L"),
    "turbidity": ("Turbidity (turb.)", "NTU"),
    "temperature": ("Temperature (temp.)", "degC"),
}


def features(folder, name):
    obj = json.loads((folder / name).read_text())
    if not (obj["numberMatched"] == obj["numberReturned"] == len(obj["features"])):
        raise ValueError(f"Partial coverage in {name}")
    for item in obj["features"]:
        geom = shapely.transform(shape(item["geometry"]), PROJECT, interleaved=False)
        yield item["properties"], geom


def route():
    net = pd.read_csv(STUDY / "derived/network.csv")
    return LineString([*zip(net.x0, net.y0, strict=True), (net.x1.iloc[-1], net.y1.iloc[-1])])


def context(line, zones, point):
    return {
        "east_m": point.x,
        "north_m": point.y,
        "crs": CRS,
        "station_nearest_m": line.project(point),
        "offset_m": line.distance(point),
        **{f"distance_z{k:02}_m": g.distance(point) for k, g in zones.items()},
    }


def observations(folder, line, zones):
    water = [g for a, g in features(folder, "fwa.json") if a["BLUE_LINE_KEY"] == 356362152]
    rows, measurements = [], []
    for a, point in features(folder, "emds.json"):
        site = a["MONITORING_LOCATION_ID"]
        item = {
            "site": site,
            "site_name": a["MONITORING_LOCATION_NAME"],
            "description": a["DESCRIPTION"],
            "site_type": a["LOCATION_TYPE"],
            "latitude": a["LATITUDE"],
            "longitude": a["LONGITUDE"],
            "coordinate_source": a["GEOREFERENCE_SOURCE"],
            "distance_to_fwa_m": min(point.distance(g) for g in water),
            **context(line, zones, point),
            "observations": a["OBSERVATION_COUNT"],
            "visits": a["FIELD_VISIT_COUNT"],
        }
        rows.append(item)
        if site not in EMDS:
            if item["observations"] != 0:
                raise ValueError(f"Review new results for {site}")
            continue
        path = f"{site}.csv"
        data = pd.read_csv(folder / path, dtype={"observed_property_name": str})
        np.testing.assert_array_equal(data.location_id, site)
        np.testing.assert_equal(len(data), item["observations"])
        np.testing.assert_allclose(data.location_latitude, item["latitude"], atol=1e-7, rtol=0)
        np.testing.assert_allclose(data.location_longitude, item["longitude"], atol=1e-7, rtol=0)
        if item["site_type"] != "River, Stream, or Creek":
            continue
        if data.observed_property_id.str.contains(
            "discharge|water level|depth|stage|velocity|gradient|channel width", case=False
        ).any():
            raise ValueError(f"Review potential new hydraulic observation at {site}")
        for label, (name, unit) in METRICS.items():
            for r in data[data.observed_property_id == name].itertuples():
                if not (
                    r.medium == "Water - Fresh"
                    and r.result_unit == unit
                    and pd.isna(r.detection_condition)
                ):
                    raise ValueError(f"Check units or censoring on {site} {label}")
                measurements.append(
                    {
                        **item,
                        "observed_date_time": r.observed_date_time,
                        "metric": label,
                        "value": r.result_value,
                        "unit": unit,
                        "observed_property_id": name,
                        "property_code": r.observed_property_name,
                        "method_detection_limit": r.method_detection_limit,
                        "medium": r.medium,
                        "device": r.field_device_type,
                        "collection_method": r.collection_method,
                        "data_classification": r.data_classification,
                        "result_status": r.result_status,
                        "result_grade": r.result_grade,
                        "qc_type": r.qc_type,
                        "source": SOURCES[path]["url"],
                    }
                )
    loc = pd.DataFrame(rows).sort_values("site")
    data = pd.DataFrame(measurements).sort_values(["observed_date_time", "metric"])
    temp = data[data.metric == "temperature"].copy()
    temp = temp.rename(columns={"value": "temperature_c"})
    temp["use"] = "creek-name sensitivity only, geolocation conflict"
    if (
        not temp.device.eq("Thermometer").all()
        or not temp.data_classification.eq("FIELD_RESULT").all()
    ):
        raise ValueError("Unexpected temperature measurement method")
    np.testing.assert_array_equal(temp.site, ["E213284", "E214328"])
    np.testing.assert_array_equal(temp.temperature_c, [2.0, 2.5])
    if (temp.distance_to_fwa_m < 300).any():
        raise ValueError("Survey position changed, revisit location check")
    return loc, temp, data[data.metric != "temperature"]


def inventory(folder, line, zones):
    fields = [
        "STREAM_SAMPLE_SITE_ID",
        "SURVEY_DATE",
        "DISCHARGE_STAGE",
        "SURVEYED_LENGTH",
        "CHANNEL_WIDTH",
        "WETTED_WIDTH",
        "POOL_DEPTH",
        "AVERAGE_DEPTH",
        "FLOOD_SIGNS",
        "WATER_TEMPERATURE",
        "TURBIDITY",
        "DATA_SOURCE",
        "ACAT_REPORT_URL",
    ]
    rows = []
    for a, point in features(folder, "fiss_all.json"):
        if a["WBODY_ID"] == 11215:
            rows.append({**{k: a[k] for k in fields}, **context(line, zones, point)})
    sites = (
        pd.DataFrame(rows)
        .sort_values("offset_m")
        .rename(columns={"AVERAGE_DEPTH": "average_depth_raw"})
    )
    np.testing.assert_equal(len(sites), 8)
    return sites


def build(folder):
    line = route()
    zones = {i: substring(line, (i - 1) / 20, i / 20, normalized=True) for i in ZONES}
    loc, temp, suspended = observations(folder, line, zones)
    rows = []
    for file in sorted(SOURCES):
        if file.endswith(".json") and not file.endswith("_meta.json"):
            geometries = [g for _, g in features(folder, file)]
            rows.append(
                {
                    "file": file,
                    "count": len(geometries),
                    **{
                        f"nearest_z{i:02}_m": min(
                            (z.distance(g) for g in geometries), default=np.nan
                        )
                        for i, z in zones.items()
                    },
                }
            )
    return {
        "locations": loc,
        "temperatures": temp,
        "suspended": suspended,
        "upstream": inventory(folder, line, zones),
        "coverage": pd.DataFrame(rows),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, default=ARCHIVE)
    p.add_argument(
        "--download",
        action="store_true",
        help="Fetch missing public observations, retaining the cache",
    )
    p.add_argument(
        "--write", action="store_true", help="Write the prepared CSV files after verification"
    )
    args = p.parse_args()
    if args.download:
        args.folder.mkdir(exist_ok=True, parents=True)
    for file, info in SOURCES.items():
        dest = args.folder / file
        if file.endswith((".pdf", "_meta.json")):
            continue
        if args.download and not dest.exists():
            with urlopen(info["url"], timeout=90) as response:
                raw = response.read()
            dest.write_bytes(raw)
        if hashlib.sha256(dest.read_bytes()).hexdigest() != info["sha256"]:
            print(f"Raw hash changed for {file}. Checking prepared values including counts.")
    for stem, frame in build(args.folder).items():
        dest = HERE / (stem + ".csv")
        text = frame.to_csv(index=False, float_format="%.8f", lineterminator="\n")
        if args.write:
            dest.write_text(text)
        elif dest.read_text() != text:
            raise ValueError(f"Prepared values differ from {dest.name}")
        print(stem, len(frame))


if __name__ == "__main__":
    main()
