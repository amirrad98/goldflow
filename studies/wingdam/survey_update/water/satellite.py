"""Review archived ICESat-2 tracks intersecting the Wingdam reporting zones.

Only ATL03 photons are summarized. No automated return classification, stage
measurement, refraction correction or bed inversion is attempted.
"""

import argparse
import hashlib
import json
import time
from pathlib import Path
from urllib.error import URLError
from urllib.request import urlopen

import numpy as np
import pandas as pd
import rasterio
import shapely as sh
from pyproj import Transformer
from shapely.geometry import LineString
from shapely.ops import substring

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[1]
SOURCES = json.loads((HERE / "satellite_sources.json").read_text())
PROJECT = Transformer.from_crs(4326, 3157, always_xy=True)
ZONES = (8, 18)


def check_cache(folder, download):
    if download:
        folder.mkdir(parents=True, exist_ok=True)
    for name, meta in SOURCES.items():
        path = folder / name
        if not path.exists() and download:
            for attempt in range(3):
                try:
                    with urlopen(meta["url"], timeout=150) as response:
                        data = response.read()
                    path.write_bytes(data)
                    break
                except (URLError, TimeoutError):
                    if attempt == 2:
                        raise
                    time.sleep(2**attempt)
        if hashlib.sha256(path.read_bytes()).hexdigest() != meta["sha256"]:
            if name == "geo.tif":
                raise ValueError("Geoid grid changed")
            print("Updated response, rechecking prepared values", name)
        if name.startswith(("atl13_", "atl24_")):
            obj = json.loads(path.read_text())
            if obj["product"] != name[:5].upper() or obj["series"]:
                raise ValueError(f"Inspect surface/bathymetry product at {name}")


def photons(path):
    rows = []
    for beam in json.loads(path.read_text()):
        count = 0
        for series in beam["series"]:
            points = series["data"]
            if len(points) != series["photon_count"]:
                raise ValueError(f"Truncated series at {path.name}")
            count += len(points)
            rows.extend((beam["beam_name"], series["name"], *point) for point in points)
        if count != beam["select_photon_count"]:
            raise ValueError(f"Truncated beam at {path.name}")
    return pd.DataFrame(
        rows, columns=["beam", "confidence", "latitude", "longitude", "ellipsoidal_m"]
    )


def candidates(folder, track, day, line, zones):
    name = f"atl03_{day}_{track}.json"
    frame = photons(folder / name)
    valid = frame.confidence.isin(["Medium", "High"])
    count = {
        "file": name,
        "date_utc": day,
        "rgt": track,
        "photons": len(frame),
        "medium_high": valid.sum(),
    }
    if not frame.empty:
        frame["east_m"], frame["north_m"] = PROJECT.transform(
            frame.longitude.to_numpy(), frame.latitude.to_numpy()
        )
        point = sh.points(frame.east_m, frame.north_m)
        frame["offset_m"] = sh.distance(line, point)
        for k, g in zones.items():
            distance = sh.distance(g, point)
            count[f"z{k:02}_nearest_any_m"] = distance.min()
            count[f"z{k:02}_nearest_signal_m"] = distance[valid].min() if valid.any() else np.nan
            count[f"z{k:02}_signal_within_25m"] = ((distance <= 25) & valid).sum()
            frame[f"z{k:02}_distance_m"] = distance
            if distance.min() < 100 and f"atl13_{day}_{track}.json" not in SOURCES:
                raise ValueError("Review additional ATL13 coverage")
        frame["station_m"] = sh.line_locate_point(line, point)
        close = frame[
            valid & (frame[["z08_distance_m", "z18_distance_m"]].min(axis=1) <= 25)
        ].copy()
        if len(close):
            close.insert(0, "rgt", track)
            close.insert(0, "date_utc", day)
            return count, close
    return count, None


def local_comparison(folder, rows):
    # CGG2013i08 assumes ITRF2008. This is only a surface plausibility screen,
    # omitting small frame and epoch corrections, not survey georeferencing.
    grid = Transformer.from_pipeline(
        "+proj=pipeline +step +proj=vgridshift +grids="
        + str((folder / "geo.tif").resolve())
        + " +multiplier=-1"
    )
    rows["approx_cgvd2013_m"] = grid.transform(
        rows.longitude.to_numpy(), rows.latitude.to_numpy(), rows.ellipsoidal_m.to_numpy()
    )[2]
    with rasterio.open(STUDY / "derived/elevation.tif") as dem:
        if dem.crs.to_epsg() != 3157:
            raise ValueError("Check DEM CRS")
        rows["dtm_m"] = [
            float(x[0]) for x in dem.sample(zip(rows.east_m, rows.north_m, strict=True))
        ]
        if (rows.dtm_m == dem.nodata).any():
            raise ValueError("Missing terrain")
    rows["surface_delta_m"] = rows.approx_cgvd2013_m - rows.dtm_m
    results = []
    for (day, rgt, beam), a in rows.groupby(["date_utc", "rgt", "beam"]):
        if f"atl24_{day}_{rgt}.json" not in SOURCES:
            raise ValueError("Review ATL24 coverage")
        b = a[a.offset_m <= 5]
        if b.empty:
            continue
        # Verify independent CSV representation of OA locations, heights and confidence.
        raw = pd.read_csv(folder / f"hl_{day}.csv")
        raw = raw[(raw.beam == beam) & (raw["confidence code"] >= 3)]

        # CSV reports height to six decimals. A final half digit can round either way.
        cols = ["latitude", "longitude", "photon height", "confidence code"]
        matched = raw[cols].to_numpy()
        target = b[["latitude", "longitude", "ellipsoidal_m"]].copy()
        target["code"] = b.confidence.map({"Medium": 3, "High": 4})
        residual = np.abs(target.to_numpy()[:, None, :] - matched[None, :, :])
        if not (residual <= [1e-12, 1e-12, 5.01e-7, 0]).all(axis=2).any(axis=1).all():
            raise ValueError(f"CSV check failed {day}")
        results.append(
            {
                "date_utc": day,
                "rgt": rgt,
                "beam": beam,
                "n": len(b),
                "high": (b.confidence == "High").sum(),
                "station_m": b.station_m.median(),
                "east_m": b.east_m.median(),
                "north_m": b.north_m.median(),
                "nearest_z08_m": b.z08_distance_m.min(),
                "nearest_z18_m": b.z18_distance_m.min(),
                "median_ellipsoidal_m": b.ellipsoidal_m.median(),
                "median_approx_cgvd2013_m": b.approx_cgvd2013_m.median(),
                "return_p10_m": b.approx_cgvd2013_m.quantile(0.1),
                "return_p90_m": b.approx_cgvd2013_m.quantile(0.9),
                "median_dtm_m": b.dtm_m.median(),
                "median_surface_delta_m": b.surface_delta_m.median(),
                "return_class": "Unclassified",
                "accepted_depth_m": None,
                "source": SOURCES[f"hl_{day}.csv"]["url"],
            }
        )
    return pd.DataFrame(results)


def build(folder):
    net = pd.read_csv(STUDY / "derived/network.csv")
    line = LineString([*zip(net.x0, net.y0, strict=True), (net.x1.iloc[-1], net.y1.iloc[-1])])
    zones = {k: substring(line, (k - 1) / 20, k / 20, normalized=True) for k in ZONES}
    granules = json.loads((folder / "ATL03.json").read_text())["feed"]["entry"]
    index = {
        (g["time_start"][:10], int(g["title"][21:25])): g["title"].split(".h5")[0] + ".h5"
        for g in granules
    }
    counts = []
    selected = []
    for name in sorted(SOURCES):
        if not name.startswith("atl03_"):
            continue
        _, day, track = name.removesuffix(".json").split("_")
        stats, a = candidates(folder, int(track), day, line, zones)
        stats["cmr_granule"] = index[day, int(track)]
        counts.append(stats)
        if a is not None:
            selected.append(a)
    catalog = pd.DataFrame(counts)
    for k in ZONES:
        col = f"z{k:02}_signal_within_25m"
        catalog[col] = catalog[col].fillna(0).astype(int)
    local = pd.concat(selected, ignore_index=True).sort_values(["date_utc", "north_m"])
    summaries = local_comparison(folder, local)
    if len(catalog) != 55 or catalog.photons.sum() != 254207 or len(summaries) != 2:
        raise ValueError("Satellite coverage changed, review subsets")
    return {
        "satellite.csv": catalog,
        "nearby_photons.csv": local,
        "satellite_screening.csv": summaries,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true", help="Retrieve missing public subsets")
    parser.add_argument("--folder", default=STUDY / "tmp/new_water", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    check_cache(args.folder, args.download)
    for filename, frame in build(args.folder).items():
        csv = frame.to_csv(index=False, float_format="%.8f", lineterminator="\n")
        if args.write:
            (HERE / filename).write_text(csv)
        elif csv != (HERE / filename).read_text():
            raise ValueError(filename + " changed")
        print(filename, len(frame))
