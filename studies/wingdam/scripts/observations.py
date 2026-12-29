"""Build local observation tables from public Wingdam records. Run with Poppler on PATH."""

from __future__ import annotations

import json
import re
import subprocess
import zipfile

import numpy as np
import pandas as pd
import rasterio
from lidar import CRS, DERIVED, RAW, TMP, E, N, S, W
from PIL import Image
from pyproj import Transformer
from shapely import force_2d, transform
from shapely.geometry import box, mapping, shape


def load(name):
    return json.loads((RAW / name).read_text())


def write(name, obj):
    (DERIVED / name).write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def transform_xy(source, x, y):
    return Transformer.from_crs(source, CRS, always_xy=True).transform(x, y, errcheck=True)


def clip(name, keys):
    area = box(W, S, E, N)
    geom = []
    source = load(name + ".geojson")
    reproj = Transformer.from_crs(26910, CRS, always_xy=True)
    for f in source["features"]:
        g = transform(
            force_2d(shape(f["geometry"])), reproj.transform, interleaved=False
        ).intersection(area)
        if g.is_empty:
            continue
        labels = {k: f["properties"].get(k) for k in keys}
        geom.append({"type": "Feature", "properties": labels, "geometry": mapping(g)})
    # Explicit projected CRS wrapper for the GoldFlow geology reader, not RFC 7946.
    write(name + ".json", {"crs": CRS, "features": geom})
    print(name, len(geom))


def flows():
    archive = load("08KE004.geojson")
    assert len(archive["features"]) == archive["numberMatched"] == 337
    df = pd.DataFrame([f["properties"] for f in archive["features"]]).sort_values("DATE")
    assert df.STATION_NUMBER.eq("08KE004").all() and df.DATE.is_unique
    df["DISCHARGE"] = df.DISCHARGE.round(3)
    assert df.DISCHARGE.notna().all() and df.DISCHARGE.ge(0).all()
    df = df[["STATION_NUMBER", "DATE", "DISCHARGE", "DISCHARGE_SYMBOL_EN"]].rename(
        columns={
            "STATION_NUMBER": "station",
            "DATE": "date",
            "DISCHARGE": "q_m3_s",
            "DISCHARGE_SYMBOL_EN": "flag",
        }
    )
    df.to_csv(DERIVED / "daily.csv", index=False)
    probs = [0.1, 0.5, 0.9, 1.0]
    scenarios = ["p10", "p50", "p90", "record_max"]
    values = pd.DataFrame(
        {
            "scenario": scenarios,
            "quantile": probs,
            "all_m3_s": df.q_m3_s.quantile(probs).round(3).values,
            "unflagged_m3_s": df[df.flag.isna()].q_m3_s.quantile(probs).round(3).values,
        }
    )
    values.to_csv(DERIVED / "flows.csv", index=False)
    x, y = transform_xy(4326, *archive["features"][0]["geometry"]["coordinates"])
    attrs = load("08KE004_station.json")["properties"]
    write(
        "gauge.json",
        {
            "station": attrs["STATION_NUMBER"],
            "name": attrs["STATION_NAME"],
            "status": attrs["STATUS_EN"],
            "area_km2": round(attrs["DRAINAGE_AREA_GROSS"], 1),
            "x": x,
            "y": y,
            "crs": CRS,
        },
    )
    print(values)
    print(df.loc[df.q_m3_s.idxmax()].to_dict())


def pdftext(n):
    return subprocess.check_output(
        ["pdftotext", "-layout", RAW / f"aris{n}.pdf", "-"], stderr=subprocess.DEVNULL
    ).decode("utf-8")


def logs():
    # Table 3 gives rounded lengths. Use the actual endpoint of each Table 7 log.
    collars = [
        ("WD14-RC01", 570118.0, 5878882.0, 965.0, 73.15, None, "No interpreted contact", 35071),
        ("WD14-RC02", 570099.0, 5878888.0, 966.0, 103.63, 87.5, "Interpreted from cuttings", 35071),
        ("WD14-RC03", 570083.0, 5878893.0, 969.0, 85.34, 68.0, "Interpreted from cuttings", 35071),
        (
            "CVG-10-10",
            568785.69,
            5877346.848,
            937.0,
            53.95,
            49.07,
            "First weathered schist, gravel below",
            36142,
        ),
        (
            "WUG11-05",
            568875.0,
            5877295.27,
            888.47,
            145.69,
            None,
            "Underground collar already in rock",
            32764,
        ),
    ]
    logs = pdftext(35071).split("Table 7: Wingdam Drill logs")[-1]
    key = {
        "Cly": "clay",
        "Slt": "mud",
        "Pbl": "pebble gravel",
        "Cbl": "cobble gravel",
        "Bldr": "boulders",
        "Dia": "diamicton",
        "Org": "organic mud",
        "Int": "interbedded",
        "Phy": "phyllite",
        "Sd": "sand",
        "Fill": "fill",
        "Tps": "topsoil",
        "X": "gouge",
        "Frac": "fracture zone",
        "Qtzt": "quartzite",
    }
    rows = []
    col = []
    with rasterio.open(DERIVED / "elevation.tif") as ds:
        for i, (id_, x, y, z, depth, contact, interpretation, report) in enumerate(collars):
            epsg = 32610 if i < 3 else 26910
            x, y = transform_xy(epsg, x, y)
            lidar_z = round(float(next(ds.sample([[x, y]]))[0]), 2)
            dip, az = (-5.48, 257.0289) if report == 32764 else (-90.0, 0.0)
            col.append(
                {
                    "dip_deg": dip,
                    "azimuth_deg": az,
                    "id": id_,
                    "x": x,
                    "y": y,
                    "elevation_m": z,
                    "depth_m": depth,
                    "lidar_m": lidar_z,
                    "difference_m": round(z - lidar_z, 2),
                    "reported_contact_m": contact,
                    "interpretation": interpretation,
                    "source": report,
                }
            )
            if i < 3:
                # Parse logged codes without treating phyllite cuttings as an in-situ bedrock observation.
                group = logs.split(id_)[1].split("WD14-RC")[0]
                pairs = re.findall(
                    r"^\s*(\d+\.\d+)\s+(\d+\.\d+)\s+\d+\.\d+\s+(.{0,42})", group, re.MULTILINE
                )
                intervals = [
                    (float(a), float(b), key[next(v for v in text.split() if v in key)])
                    for a, b, text in pairs
                ]
                assert intervals[-1][1] == depth
            elif i == 3:
                # ARIS 36142 PDF p.26 Table 8. Preserve the anomalous intervening gravel.
                edges = [
                    0,
                    2.44,
                    4.57,
                    7.01,
                    11.89,
                    14.33,
                    22.56,
                    26.21,
                    28.04,
                    30.78,
                    32.92,
                    38.40,
                    38.71,
                    42.67,
                    44.50,
                    46.63,
                    47.55,
                    49.07,
                    49.99,
                    50.90,
                    53.95,
                ]
                lith = (
                    ["sand", "sand/gravel", "gravel/clay", "till"]
                    + ["clay"] * 5
                    + [
                        "silt/clay",
                        "sand",
                        "gravel",
                        "sand",
                        "sand/silt",
                        "silt",
                        "sand",
                        "gravel",
                        "weathered schist",
                        "gravel",
                        "weathered schist",
                    ]
                )
                intervals = list(zip(edges[:-1], edges[1:], lith, strict=True))
            else:
                # 32764 PDF pp.44-46. Along-hole depths from an underground collar.
                # Two gaps in the original depth pairs must not be bridged.
                pages = pdftext(32764).split(chr(12))[43:46]
                endpoints = re.findall(
                    r"^\s*(\d+\.\d+)\s+(\d+\.\d+)\b", chr(10).join(pages), re.MULTILINE
                )
                lith = [
                    "quartzite",
                    "arkose",
                    "quartzite",
                    "pelite",
                    "quartzite",
                    "pelite",
                    "quartzite",
                    "quartzite",
                    "quartzite",
                    "transition",
                    "quartz vein",
                    "pelite/quartzite",
                    "quartzite",
                    "contact zone",
                    "argillite",
                    "quartz vein",
                    "argillite",
                    "quartz vein",
                    "argillite",
                    "deformed rock",
                    "transition",
                    "quartzite",
                    "quartzite",
                ]
                intervals = [
                    (float(a), float(b), k) for (a, b), k in zip(endpoints, lith, strict=True)
                ]
                assert intervals[-1][1] == depth
            for a, b, label in intervals:
                rows.append(
                    {
                        "id": id_,
                        "x": x,
                        "y": y,
                        "elevation_m": z,
                        "depth_m": depth,
                        "dip_deg": dip,
                        "azimuth_deg": az,
                        "top_m": a,
                        "bottom_m": b,
                        "lithology": label,
                    }
                )
    pd.DataFrame(col).to_csv(DERIVED / "collars.csv", index=False)
    table = pd.DataFrame(rows)
    assert len(table) == 206
    table.to_csv(DERIVED / "logs.csv", index=False)
    print(table.groupby("id").size())
    # Long list of additional records for review, with no interpretation of private well metadata.
    inventory = []
    for f in load("aris.geojson")["features"]:
        p = f["properties"]
        inventory.append(
            {
                k: p[k]
                for k in [
                    "ARIS_NUMBER",
                    "REPORT_YEAR",
                    "PROPERTY_NAME",
                    "GENERAL_WORK_TYPES",
                    "ASSESSMENT_REPORT_TITLE",
                    "UTM_EASTING_NAD83",
                    "UTM_NORTHING_NAD83",
                ]
            }
        )
    pd.DataFrame(inventory).sort_values("REPORT_YEAR").to_csv(
        DERIVED / "assessment_index.csv", index=False
    )


def magnetics():
    # Local ground profile. The source is a printed graph, NOT a digital measurement table.
    p = TMP / "magnetic_plot"
    subprocess.run(
        [
            "pdftoppm",
            "-f",
            "17",
            "-l",
            "17",
            "-r",
            "216",
            "-singlefile",
            "-x",
            "228",
            "-y",
            "1530",
            "-W",
            "1840",
            "-H",
            "280",
            "-png",
            RAW / "aris32493.pdf",
            p,
        ],
        check=True,
    )
    pixels = np.asarray(Image.open(p.with_suffix(".png")).convert("RGB"), float)
    gps = sorted(
        [
            tuple(map(int, v))
            for v in re.findall(r"(\d+)\s+(\d+)\s+(569\d{3})\s+(587\d{4})\s+5\b", pdftext(32493))
        ]
    )
    assert {p[0] for p in gps} == set(range(1, 176)) - {44, 45, 46}
    result = []
    for num, m, e, n in gps:
        assert (num - 1) * 5 == m
        xpix = round(78 + 1.979 * m)
        crop = pixels[80:218, xpix - 2 : xpix + 3, :]
        # Dark blue plotted line against neutral grey axes and white background.
        strength = (255 - crop[:, :, 0]) * np.maximum(0, crop[:, :, 2] - crop[:, :, 0] - 4)
        ys = np.where(strength > strength.max() * 0.35)[0] + 80
        assert len(ys) > 0
        nt = 57000 - (float(np.median(ys)) - 71.5) * 1600 / 155.5
        x, y = transform_xy(32610, e, n)
        result.append(
            {
                "x": x,
                "y": y,
                "value": int(round(nt, -1)),
                "profile": "Lightning_01",
                "distance_m": m,
                "electrode": num,
                "source": "ARIS 32493 p.17 digitized, normalized",
            }
        )
    df = pd.DataFrame(result)
    df.to_csv(DERIVED / "magnetic_profile.csv", index=False)
    print("Approximate TMI range (nT)", df.value.min(), df.value.max())
    # A different survey, with a different reference level. Do not merge the two values.
    with zipfile.ZipFile(RAW / "aris42501Z.zip") as z:
        filename = next(f for f in z.namelist() if f.endswith("_csv.csv"))
        a = pd.read_csv(z.open(filename), skiprows=9, usecols=[0, 1, 2, 5, 8, 12, 19])
    assert a["UTM Zone"].eq("10N").all()
    a["x"], a["y"] = transform_xy(32610, a.Easting.to_numpy(), a.Northing.to_numpy())
    b = a[a.x.between(W, E) & a.y.between(S, N)].copy()
    b = b.rename(
        columns={"Final Total Magnetic Intensity (TMI)": "value", "Line": "profile", "AGL": "agl_m"}
    )
    b[["x", "y", "value", "profile", "Date", "agl_m"]].to_csv(
        DERIVED / "uav_south.csv", index=False
    )
    print("UAV within terrain", len(b), b.y.max())


def digital_archives():
    """Spatially screen the exploration archives independently of release/flow assumptions."""
    import io

    # Final total magnetic intensity and residual intensity are different channels.
    # UTM metadata and XYZ longitude/latitude provide independent CRS checks.
    with zipfile.ZipFile(RAW / "aris39999Z.zip") as archive:
        source = next(n for n in archive.namelist() if n.endswith(".XYZ"))
        assert b'wellknown_epsg="32610"' in archive.read(source[:-4] + ".gdb.xml")
        with archive.open(source) as stream:
            df = pd.read_csv(
                stream,
                comment="/",
                sep=r"\s+",
                header=None,
                usecols=[0, 1, 3, 4, 6, 9, 20, 21, 24],
                na_values="*",
            )
    df.columns = ["e", "n", "lat", "lon", "agl_m", "track_m", "value", "igrf_nt", "rmi_nt"]
    assert len(df) == 659912
    # Preserve row id, which allows exact recovery from the original XYZ.
    df["sample_index"] = df.index
    a = df[df.e.between(W - 10, E + 10) & df.n.between(S - 10, N + 10)].copy()
    e, n = Transformer.from_crs(4326, 32610, always_xy=True).transform(a.lon, a.lat)
    assert np.hypot(a.e - e, a.n - n).max() < 0.03
    a["x"], a["y"] = transform_xy(32610, a.e.to_numpy(), a.n.to_numpy())
    a = a[a.x.between(W, E) & a.y.between(S, N)].copy()
    assert (a.value - a.igrf_nt - a.rmi_nt).abs().max() < 0.051
    assert not a.value.isna().any()
    a[["sample_index", "x", "y", "value", "rmi_nt", "igrf_nt", "agl_m", "track_m"]].to_csv(
        DERIVED / "aeromagnetic_2020.csv", index=False
    )
    print("Airborne observations", len(a), a.value.min(), a.value.max())
    # Keep observations and accuracy while omitting all personal metadata.
    with zipfile.ZipFile(RAW / "aris42607Z.zip") as archive:
        tab = pd.read_excel(io.BytesIO(archive.read("WD2023_geostations.xlsx")))
    assert tab.utm_datum.eq("NAD83").all() and tab.utm_zone.eq("10N").all()
    tab["x"], tab["y"] = transform_xy(26910, tab.e_utm.to_numpy(), tab.n_utm.to_numpy())
    tab = tab[tab.x.between(W, E) & tab.y.between(S, N)].copy()
    tab["exposure"] = np.select(
        [tab.stat_num.isin(["MGWDG005", "MGWDG011"]), tab.stat_num.eq("MGWDG009")],
        ["exposure uncertain", "subcrop"],
        default="outcrop",
    )
    tab["metasediments_reported"] = tab.notes.str.contains("metased", case=False)
    tab["quartz_veining_reported"] = tab.notes.str.contains("qtz |quartz vein", case=False)
    tab[
        [
            "stat_num",
            "x",
            "y",
            "loc_acc_m",
            "exposure",
            "metasediments_reported",
            "quartz_veining_reported",
        ]
    ].to_csv(DERIVED / "field_stations_2023.csv", index=False)
    print("Geological field stations", len(tab))
    points = []
    with zipfile.ZipFile(RAW / "aris40787Z.zip") as archive:
        for name in archive.namelist():
            if not name.endswith(".zip"):
                continue
            with zipfile.ZipFile(io.BytesIO(archive.read(name))) as group:
                for file in group.namelist():
                    if not file.endswith(".txt"):
                        continue
                    text = group.read(file)
                    assert b"NAD83" in text
                    points += re.findall(rb"10U\s+(\d+)\s+(\d+)", text)
    x, y = transform_xy(26910, *np.array(points, dtype=float).T)
    assert len(x) > 200 and not np.any((x >= W) & (x <= E) & (y >= S) & (y <= N))
    print("IP waypoint rows outside area", len(x))


if __name__ == "__main__":
    DERIVED.mkdir(exist_ok=True)
    TMP.mkdir(exist_ok=True)
    flows()
    clip(
        "geology",
        ["GEOLOGY_UNIT_CODE", "STRATIGRAPHIC_NAME", "ROCK_TYPE_DESCRIPTION", "BEDROCK_UNIT_ID"],
    )
    clip("faults", ["FAULT_ID", "FAULT_TYPE"])
    clip("fwarivers", ["WATERBODY_POLY_ID", "GNIS_NAME_1"])
    clip("fwa", ["LINEAR_FEATURE_ID", "GNIS_NAME", "BLUE_LINE_KEY", "DOWNSTREAM_ROUTE_MEASURE"])
    logs()
    magnetics()
    digital_archives()
