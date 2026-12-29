"""Small Earth overlay with ordinary KML styles. No base tiles or raw bank lines."""

import tempfile
from pathlib import Path
from xml.etree import ElementTree as et
from zipfile import ZIP_DEFLATED, ZipFile

import geopandas as gpd
import numpy as np
import pyogrio
from paired import OUT, ZONES

NS = "http://www.opengis.net/kml/2.2"
et.register_namespace("", NS)


def add(parent, key, value=None, **attrs):
    node = et.SubElement(parent, f"{{{NS}}}{key}", attrs)
    if value is not None:
        node.text = str(value)
    return node


def build():
    root = et.Element(f"{{{NS}}}kml")
    document = add(root, "Document")
    add(document, "name", "Lightning Creek · Zones 08 and 18")
    add(document, "open", 1)
    add(
        document,
        "description",
        "GoldFlow 0.3. Historical gauge flows on modern terrain. Simulated retention in gravel with an assumed supply. No measured gold distribution. Select a reach for counts or a square for model agreement. Source data include the Province of BC and Environment and Climate Change Canada, under the respective Open Government Licences. Derived bank widths use BC TRIM. No original TRIM bank lines included.",
    )
    styles = {
        "zone": ("da77654e", 3, None),
        "z08": ("ff656f06", 5, None),
        "z18": ("ff2950ad", 5, None),
        "cut": ("ff816d3b", 1.7, None),
        "low": ("77ffffff", 1, "9260c6f4"),
        "high": ("77ffffff", 1, "cb264bae"),
        "some": ("77ffffff", 0.8, "79cfd8df"),
    }
    for name, (stroke, width, fill) in styles.items():
        s = add(document, "Style", id=name)
        line = add(s, "LineStyle")
        add(line, "color", stroke)
        add(line, "width", width)
        if fill:
            add(add(s, "PolyStyle"), "color", fill)
    refs = {}

    def group(title, description, show=True):
        folder = add(document, "Folder")
        add(folder, "name", title)
        add(folder, "visibility", int(show))
        add(folder, "description", description)
        refs[title] = []
        return folder

    def draw(folder, g, name, desc, style=None):
        title = folder.findtext(f"{{{NS}}}name")
        refs[title].append(g)
        item = add(folder, "Placemark")
        add(item, "name", name)
        add(item, "visibility", folder.findtext(f"{{{NS}}}visibility"))
        add(item, "description", desc)
        if style:
            add(item, "styleUrl", "#" + style)
        obj = add(item, g.geom_type)
        if g.geom_type == "Polygon":
            obj = add(add(obj, "outerBoundaryIs"), "LinearRing")
            coords = g.exterior.coords
        else:
            coords = g.coords
        add(obj, "coordinates", " ".join(f"{x:.9f},{y:.9f},0" for x, y in coords))

    def layer(name):
        return gpd.read_file(OUT / "Survey.gpkg", layer=name, engine="pyogrio").to_crs(4326)

    main = group(
        "01 Channel",
        "1938, 1939 and 1940 in order. Zone 08 in teal, 18 in rust. Values are simulated means per release.",
    )
    for row in layer("simulated_zones").itertuples():
        draw(
            main,
            row.geometry,
            row.name,
            f"From {row.from_m:,.1f} to {row.to_m:,.1f} m along the route. Of {row.calendar_day2:.2f} eligible parcels per run, {row.calendar_day105:.2f} never restarted ({row.calendar_held_pct:.1f}%). Across six possible beds the mean number held ranges from {row.bed_low_n:.2f} to {row.bed_high_n:.2f}. Among the same starting IDs, {row.five_held:.2f} per run stayed through all five flow histories. The tests use 16 releases each. No natural gold grade is inferred.",
            f"z{row.zone:02}" if row.zone in ZONES else "zone",
        )
    for zone in ZONES:
        folder = group(
            f"0{2 + ZONES.index(zone)} Zone {zone:02} agreement",
            "Orange squares hold at least 2% of this zone’s simulated survivors in each of 12 tests with some pore access. Yellow squares have a smaller positive shared fraction. Grey squares held grains in only some tests. Neither zone retained a parcel when all pore entry was closed.",
        )
        data = layer("simulated_twelve_beds_10m")
        for r in data[data.zone == zone].itertuples():
            draw(
                folder,
                r.geometry,
                f"Zone {zone:02} · {r.common_pct:.2f}% shared",
                f"10 m cell in {r.represented} of 12 tests with some pore access. Lowest share of this zone’s final residents among those 12 is {r.common_pct:.2f}%. Mean count per run ranges from {r.min_per_run:.2f} to {r.max_per_run:.2f}. Positions can shift by more than a cell. No predicted grade.",
                "some" if r.represented < 12 else "low" if r.common_pct < 2 else "high",
            )
    evidence = group(
        "04 Survey references",
        "2021 field observations and an interpreted 2015 seismic crossing. Positions may differ across registrations.",
    )
    for row in layer("stream_sites_2021").itertuples():
        draw(
            evidence,
            row.geometry,
            f"Bar or trap · {row.sample_id}",
            f"BC ARIS 40787, {row.site_type}. Cobbles {row.cobble_pct:g}%, pebbles {row.pebble_pct:g}%, sand {row.sand_pct:g}%, silt and clay {row.silt_clay_pct:g}%, organic matter {row.organics_pct:g}%. No exposed rock recorded here. Visual description without a sieve analysis.",
        )
    crossing = layer("SL15_5_profile").query("feature=='route crossing'").iloc[0]
    draw(
        evidence,
        crossing.geometry,
        "SL15-5 · interpreted rock",
        f"BC ARIS 36142, 2015. Drawn survey surface to interpreted deep rock is {crossing.surface_to_rock_m:.2f} m. Water depth and fracture openings are unknown.",
    )
    cuts = group(
        "05 Model sections", "Transverse sampling lines. No measured underwater points.", False
    )
    for r in layer("simulated_sections").itertuples():
        draw(
            cuts,
            r.geometry,
            f"Zone {r.zone:02} · section {r.section:02}",
            f"Station {r.station_m:.1f} m. Derived 1996 BC TRIM high-water span {r.bank_span_m:.1f} m. Stage unknown. On the LiDAR surface the predicted maximum depth at 49.3 m³/s is {r.area_q49300_max_depth_m:.2f} m. The line is a model sampling section.",
            "cut",
        )
    return et.tostring(root, encoding="utf-8", xml_declaration=True), refs


def write():
    data, refs = build()
    dest = OUT / "Survey.kmz"
    with ZipFile(dest, "w", compression=ZIP_DEFLATED) as z:
        z.writestr("doc.kml", data)
    with ZipFile(dest) as z, tempfile.TemporaryDirectory() as folder:
        body = z.read("doc.kml")
        assert len(et.fromstring(body).findall(f".//{{{NS}}}Placemark")) == sum(
            map(len, refs.values())
        )
        path = Path(folder) / "doc.kml"
        path.write_bytes(body)
        if "LIBKML" in pyogrio.list_drivers():
            for title, geoms in refs.items():
                saved = gpd.read_file(path, layer=title, engine="pyogrio")
                assert len(saved) == len(geoms) and saved.crs.to_epsg() == 4326
                expected = gpd.GeoSeries(geoms, crs=4326)
                delta = saved.to_crs(3157).geometry.hausdorff_distance(expected.to_crs(3157))
                assert np.isfinite(delta).all() and delta.max() < 0.001
    print(dest.name, sum(map(len, refs.values())), "features")


if __name__ == "__main__":
    write()
