"""Optional raw-source check. The smaller derived records alone suffice for screen.py."""

import hashlib
import io
import json
import re
import subprocess
import zipfile
from pathlib import Path

import pandas as pd
from pyproj import Transformer
from shapely import LineString, distance, points
from shapely.ops import substring

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[1]
EAST = Transformer.from_crs(26910, 3157, always_xy=True)


def verify(path, expected):
    with path.open("rb") as fp:
        if hashlib.file_digest(fp, "sha256").hexdigest() != expected:
            raise ValueError(f"Source digest changed for {path.name}. Recheck against the report.")


def table(folder, report, name, sheet=0, skip=1):
    import openpyxl

    with zipfile.ZipFile(folder / f"aris{report}Z.zip") as z:
        (member,) = [k for k in z.namelist() if k.endswith(name)]
        w = openpyxl.load_workbook(io.BytesIO(z.read(member)), read_only=True, data_only=True)
        rows = list(w.worksheets[sheet].values)
        w.close()
    data = pd.DataFrame(rows[skip:])
    data.index += skip + 1
    return data


def directions(year, df, slots, xy, station):
    for row, v in df.iterrows():
        for group, (kind, angle, dip) in enumerate(slots, 1):
            if str(v[kind]).strip().lower() not in ("fracture", "joint"):
                continue
            # The 2020 sheet calls this column Azimuth, the 2021 sheet calls it Strike.
            yield {
                "aris": 39999 if year == 2020 else 40787,
                "row": row,
                "structure_no": group,
                "id": v[station],
                "east_26910": v[xy],
                "north_26910": v[xy + 1],
                "kind": v[kind].lower(),
                "subtype": v[25] if year == 2020 and group == 1 else None,
                "angle_field": "Azimuth" if year == 2020 else "Strike",
                "angle_deg": v[angle],
                "dip_deg": v[dip],
                "alternate_lon": v[38] if year == 2021 else None,
                "alternate_lat": v[39] if year == 2021 else None,
                "exposure": v[5] if year == 2021 else None,
            }


def geo_data(folder):
    a = table(folder, 39999, "2020 Complete Rock Assay.xlsx")
    b = table(folder, 40787, "Rock Assay Complete 2021.xlsx")
    c = table(folder, 40923, "Complete Rock Prospecting 2022.xlsx")
    rows = [
        *directions(2020, a, [(13, 15, 16), (26, 27, 28), (29, 30, 31)], 5, 1),
        *directions(2021, b, [(30, 31, 32)], 40, 2),
    ]
    if any(c[i].str.lower().isin(["joint", "fracture"]).any() for i in [43, 48, 53]):
        raise ValueError("Unreviewed orientations in the 2022 survey")
    if len(rows) != 44:
        raise ValueError("Unexpected number of joint and fracture observations")
    h = table(folder, 39999, "2020 Complete Soils.xlsx")
    d = table(folder, 40787, "Stream Samples Assay Complete 2021.xlsx")
    e = table(folder, 40923, "Complete Stream Sediments 2022.xlsx")
    f = table(folder, 42607, "Appendix 1.xlsx", 1, 2)
    n = pd.read_csv(STUDY / "derived/network.csv")
    route = LineString([*zip(n.x0, n.y0, strict=True), (n.x1.iloc[-1], n.y1.iloc[-1])])
    lines = [route] + [substring(route, (z - 1) / 20, z / 20, normalized=True) for z in (8, 18)]
    seen = []

    def add(d, report, sheet, i, idx, x, note):
        v = d.loc[i]
        seen.append(
            {
                "aris": report,
                "source": sheet,
                "row": i,
                "id": str(v[idx]).removesuffix(".0"),
                "east_26910": v[x],
                "north_26910": v[x + 1],
                "kind": note,
            }
        )

    # Keep the closest positive observations to each target and to the whole route.
    for report, label, data, field, value, idx, x, meaning in [
        (39999, "soils", h, 14, "bedrock", 1, 24, "Soil parent material classified as bedrock"),
        (40787, "stream", d, 25, "yes", 2, 40, "Bedrock exposed at a secondary stream"),
        (40923, "stream", e, 35, "yes", 1, 4, "Bedrock exposed outside the study corridor"),
        (42607, "soil", f, 18, "true", 0, 5, "Outcrop recorded during soil survey"),
    ]:
        selected = data.loc[data[field].astype(str).str.lower() == value].dropna(subset=[x, x + 1])
        xy = points(*EAST.transform(selected[x].to_numpy(float), selected[x + 1].to_numpy(float)))
        keep = {selected.index[distance(seg, xy).argmin()] for seg in lines}
        for i in sorted(keep):
            add(data, report, label, i, idx, x, meaning)
    add(a, 39999, "rock", 41, 1, 5, "Fold axial surface in outcrop")
    add(b, 40787, "rock", 361, 3, 40, "Clay at a fault in the mine decline")
    add(c, 40923, "rock", 9, 1, 4, "Foliation at mapped outcrop")
    add(c, 40923, "rock", 10, 1, 4, "Foliation at mapped outcrop")
    for i in [54, 99, 100, 101, 102, 103]:
        if d.loc[i, 25] != "No":
            raise ValueError("Check modern channel exposure records")
        add(d, 40787, "stream", i, 2, 40, "No exposed bedrock reported")
    return pd.DataFrame(rows), pd.DataFrame(seen)


def drill_data(folder):
    txt = subprocess.check_output(
        ["pdftotext", "-layout", "-f", "122", "-l", "590", str(folder / "aris39999.pdf"), "-"],
        text=True,
    )
    pages = dict(enumerate(txt.split("\f"), 122))
    overview = {}
    for p in (122, 159):
        for line in pages[p].splitlines():
            row = line.split()
            if len(row) >= 7 and row[0].startswith(("WD20-", "WD21-")) and row[-6] == "10":
                overview[row[0]] = (p, *map(float, row[-5:]))
    holes = []
    for p, body in pages.items():
        hole = re.search(r"Hole Number:\s*(WD\d\d-\d\d)", body)
        if not hole or "Collar Survey" not in body:
            continue
        if "NAD83 / UTM zone 10N" not in body:
            raise ValueError("Unexpected drill grid")

        def measure(tag, body=body):
            return float(re.search(tag + r":\s*([\d.,]+)", body)[1].replace(",", ""))

        casing = re.search(r"^\s*0\s+([.0-9]+)\s+CAS - Casing", body, re.MULTILINE)
        az, dip = re.search(r"\b0\s+Collar Wingdam\s+\S+\s+([\d.]+)\s+([-\d.]+)", body).groups()
        src, x, y, elev, a, dd = overview[hole[1]]
        holes.append(
            {
                "id": hole[1],
                "aris": 39999,
                "pdf_page": p,
                "east_26910": measure("Easting"),
                "north_26910": measure("Northing"),
                "elevation_log_m": measure("Elevation"),
                "azimuth_deg": float(az),
                "dip_deg": float(dip),
                "casing_md_m": float(casing[1]),
                "summary_page": src,
                "summary_east": x,
                "summary_north": y,
                "summary_elevation_m": elev,
                "summary_azimuth_deg": a,
                "summary_dip_deg": dd,
            }
        )
    if len(holes) != 21:
        raise ValueError("Expected 21 distinct drill logs")
    intervals = []
    for p, code in [
        (292, "WD21-20"),
        (299, "WD21-21"),
        (300, "WD21-21"),
        (243, "WD21-17"),
        (392, "WD20-05"),
    ]:
        if code not in pages[p]:
            raise ValueError(f"Unexpected drill page {p}")
        for start, end, cls in re.findall(
            r"^\s*([\d.]+)\s*-\s*([\d.]+)\s+F\s+(Tr|W|M|S)\b", pages[p], re.MULTILINE
        ):
            intervals.append(
                {
                    "id": code,
                    "aris": 39999,
                    "pdf_page": p,
                    "from_md_m": float(start),
                    "to_md_m": float(end),
                    "code": cls,
                }
            )
    return pd.DataFrame(holes).sort_values("id"), pd.DataFrame(
        intervals
    ).drop_duplicates().sort_values(["id", "from_md_m"])


def from_archive(folder):
    hashes = json.loads((HERE / "sources.json").read_text())["inputs"]
    for file, digest in hashes.items():
        verify(folder / file, digest["sha256"])
    fractures, sites = geo_data(folder)
    collars, logs = drill_data(folder)
    return {
        "structure_readings": fractures,
        "site_checks": sites,
        "drill_casing": collars,
        "fracture_intervals": logs,
    }
