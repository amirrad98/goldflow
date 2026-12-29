"""GIS export. Survey evidence and simulated positions occupy separate named layers."""

import argparse
import json
import sqlite3

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
import shapely as sh
from paired import HERE, METHODS, OUT, SCENES, SEEDS, STUDY, ZONES
from results import SUMMARY, aggregate
from shapely.ops import substring
from stability import ROUTE, member_table, subzones

CRS = 3157


def points(frame, x="x_m", y="y_m"):
    return gpd.GeoDataFrame(frame.copy(), geometry=sh.points(frame[x], frame[y]), crs=CRS)


def stretches(tab):
    lines = [substring(ROUTE, a, b) for a, b in zip(tab.from_m, tab.to_m, strict=True)]
    np.testing.assert_allclose(sh.length(lines), tab.to_m - tab.from_m, atol=1e-4)
    return gpd.GeoDataFrame(tab.copy(), geometry=lines, crs=CRS)


def survey_layers():
    """Source positions are unshifted. Drill-point data represent collars only."""
    bars = pd.read_csv(HERE / "gravel/observations.csv")
    yield "stream_sites_2021", points(bars.assign(source="ARIS 40787"), "x", "y")
    sites = pd.read_csv(HERE / "gravel/placements.csv").query("site==5")
    card = pd.read_csv(HERE / "gravel/cards.csv").query("site==5")
    sites = sites.merge(card, on="site", validate="many_to_one")
    yield (
        "one_1995_card_alternatives",
        points(sites.assign(source="BC CA964 p. 19"), "e_3157", "n_3157"),
    )
    locations = pd.read_csv(HERE / "gauging/positions.csv")
    visit = pd.read_csv(HERE / "gauging/field.csv").dropna(subset=["q_m3_s"])
    checks = locations.merge(visit, on="site", validate="many_to_one", how="left")
    if len(checks) != 9 or checks.q_m3_s.isna().any():
        raise ValueError("Review historical measurements and map registrations")
    yield (
        "three_1987_map_fits",
        points(
            checks.assign(
                source="Environment Canada, Godin (1988). Three registrations of one visit."
            ),
            "map_east_3157_m",
            "map_north_3157_m",
        ),
    )
    group = OUT / "flow/area/structure"
    for k, out in [
        ("structure_readings", "fracture_joint_orientations"),
        ("drill_casing", "collars"),
        ("site_checks", "exposure_context"),
    ]:
        data = pd.read_csv(group / (k + ".csv"))
        yield out, points(data)
    rock = json.loads((HERE / "rock/evidence.geojson").read_text())
    thrust = [a for a in rock["features"] if a["properties"]["category"] == "Regional thrust trace"]
    assert len(thrust) == 1
    yield "regional_thrust", gpd.GeoDataFrame.from_features(thrust, crs=4326).to_crs(CRS)
    for source, name in [
        ("seismic_crossing", "SL15_5_profile"),
        ("drift1959", "V3_V2_location_alternatives"),
    ]:
        data = pd.read_csv(HERE / "water" / (source + ".csv"))
        yield name, points(data, "east_m", "north_m")
    hist = pd.read_csv(HERE / "water/historical_location_check.csv").query(
        "method=='five workings marks'"
    )
    drawing = pd.read_csv(HERE / "water/historical_sections.csv")
    fields = [
        "section",
        "across_stream_span_m",
        "drawn_blue_height_m",
        "drawn_bed_to_rock_m",
        "status",
        "source",
    ]
    hist = hist.merge(drawing[fields], on="section", validate="one_to_one")
    yield "drawn_sections_1938", points(hist, "east_m", "north_m")
    survey = pd.read_csv(HERE / "rock/technical.csv")
    mid = survey[["x_m", "y_m"]].to_numpy()
    normal = survey[["ux", "uy"]].to_numpy()
    lines = sh.linestrings(
        mid[:, None, :]
        + normal[:, None, :] * survey[["start_offset_m", "end_offset_m"]].to_numpy()[:, :, None]
    )
    np.testing.assert_allclose(sh.length(lines), survey.optical_span_m, atol=1e-6)
    yield "visible_water_spans", gpd.GeoDataFrame(survey, geometry=lines, crs=CRS)
    from section_view import stations

    frame, sections = stations()
    np.testing.assert_allclose(sh.length(sections), 140, atol=1e-6)
    comparison = frame[["zone", "section", "station_m", "optical_span_m", "bank_span_m"]].merge(
        survey[["zone", "section", "source", "pdf_page"]],
        how="left",
        on=["zone", "section"],
        validate="one_to_one",
    )
    hyd = pd.read_csv(OUT / "observations/bank_sections.csv")
    for bed in ["area", "relief"]:
        for q in [0.510, 3.95, 4.70, 10.4, 22.5, 49.3]:
            data = hyd[(hyd.surface == bed) & (hyd.q_m3_s == q)]
            prefix = f"{bed}_q{round(q * 1000)}_"
            group = data[["zone", "section", "continuous_width_m", "max_depth_m"]].rename(
                columns={
                    "continuous_width_m": prefix + "axis_width_m",
                    "max_depth_m": prefix + "max_depth_m",
                }
            )
            comparison = comparison.merge(
                group, on=["zone", "section"], validate="one_to_one", how="left"
            )
    assert len(comparison) == 24 and comparison.optical_span_m.notna().sum() == 12
    assert not comparison.filter(regex=r"^(area_|relief_)").isna().any().any()
    comparison["description"] = (
        "Model widths and depths. Q in L/s. Derived 1996 BC TRIM bank span. Unknown image flows."
    )
    yield "simulated_sections", gpd.GeoDataFrame(comparison, geometry=sections, crs=CRS)


def zone_layer(preview):
    tables = []
    if preview:
        frame = pd.concat(
            [aggregate(c, m)["zones"] for c in ("combined", "original") for m in METHODS]
        )
    else:
        frame = pd.read_csv(SUMMARY / "zones.csv")
    table = frame.query("case=='combined' and method=='linear'").set_index("zone")
    base = table[["from_m", "to_m"]].copy()
    base["name"] = [f"Zone {z:02d}" for z in table.index]
    base["meaning"] = "Simulated means per 5000 parcels, 16 runs. No inferred grades."
    tables.append(base)
    for case, method, prefix in [
        ("combined", "linear", "main"),
        ("combined", "cell", "cell"),
        ("combined", "reach", "reach"),
        ("original", "linear", "prior"),
        ("relief", "linear", "profile"),
        ("spring", "linear", "temp"),
        ("aligned1938", "linear", "y1938"),
        ("aligned1940", "linear", "y1940"),
    ]:
        d = frame[(frame.case == case) & (frame.method == method)].set_index("zone")
        if preview and not len(d):
            continue
        np.testing.assert_array_equal(d.index, np.arange(1, 21))
        u = d[["anchor_n", "held_n", "survival_pct", "rank", "total_rest_n"]]
        tables.append(u.add_prefix(prefix + "_"))
    if not preview:
        year = (
            pd.read_csv(OUT / "sequence/summary.csv")
            .query("method=='linear' and order=='chronological'")
            .set_index("zone")
        )
        tables.append(
            year[["day2", "day35", "day70", "day105", "held_pct", "rank"]].add_prefix("calendar_")
        )
        shared = pd.read_csv(OUT / "sequence/intersection.csv").set_index("zone")
        tables.append(
            pd.DataFrame({"five_held": shared.in_all_five / SEEDS, "five_held_pct": shared.pct_all})
        )
        cases = pd.read_csv(OUT / "crossed/summary.csv").groupby("zone").day105
        tables.append(pd.DataFrame({"bed_low_n": cases.min(), "bed_high_n": cases.max()}))
        np.testing.assert_array_equal(year.day105 * SEEDS, shared.chronological)
    return stretches(pd.concat(tables, axis=1).reset_index())


def export_raster(data, folder):
    """Non-overlapping 10 m bins. Empty bins are undefined and may lie outside the stream."""
    with rasterio.open(STUDY / "derived/elevation.tif") as ds:
        l, b, r, t = ds.bounds
    dx = 10
    h, w = int((t - b) / dx), int((r - l) / dx)
    arrays = []
    labels = []
    for case in data.case.unique():
        for method in ("linear", "cell"):
            sub = data[(data.case == case) & (data.method == method)]
            x = ((sub.x_m - l) // dx).astype(int)
            y = ((t - sub.y_m) // dx).astype(int)
            counts = np.zeros((h, w), float)
            np.add.at(counts, (y, x), 1.0)
            assert counts.sum() == len(sub)
            for d in (2, 35, 70, 105):
                held = np.ones(len(x), bool) if d == 2 else sub[f"held_d{d}"].to_numpy()
                n = np.zeros_like(counts)
                np.add.at(n, (y[held], x[held]), 1.0)
                assert n.sum() == held.sum()
                arrays.append(np.where(counts > 0, n / SEEDS, -9999).astype("float32"))
                labels.append(f"{case}_{method}_held_d{d}")
    with rasterio.open(
        folder / "Residence.tif",
        "w",
        driver="GTiff",
        compress="deflate",
        predictor=3,
        count=len(labels),
        width=w,
        height=h,
        dtype="float32",
        crs=CRS,
        nodata=-9999,
        transform=rasterio.transform.from_origin(l, t, dx, dx),
    ) as ds:
        for i, (a, label) in enumerate(zip(arrays, labels, strict=True), 1):
            ds.write(a, i)
            ds.set_band_description(i, label)
            ds.set_band_unit(i, "mean parcels per 100 m2 cell")
        ds.update_tags(
            meaning="Simulated no-restart counts per run. Day 2 is eligibility. Nodata where none eligible."
        )
    with rasterio.open(folder / "Residence.tif") as ds:
        np.testing.assert_array_equal(ds.read(), np.stack(arrays))
        assert ds.crs.to_epsg() == CRS and ds.descriptions == tuple(labels)
    pd.DataFrame({"band": np.arange(1, len(labels) + 1), "measure": labels}).to_csv(
        folder / "bands.csv", index=False
    )


def simulated(scenes, folder):
    stops = []
    pieces = []
    for case in scenes:
        for method in METHODS:
            t = member_table(case, method)
            part = pd.DataFrame(subzones(t)).assign(case=case, method=method)
            pieces.append(part)
            if method != "reach":
                stops.append(t)
    stops = pd.concat(stops, ignore_index=True)
    export_raster(stops, folder)
    yield "simulated_parts", stretches(pd.concat(pieces, ignore_index=True))
    focus = stops[stops.zone.isin(ZONES)].copy()
    for case in scenes:
        sub = focus[focus.case == case]
        assert len(sub) > 0
        yield "simulated_stops_" + case, points(sub)
    if folder == OUT:
        ids = pd.read_csv(OUT / "sequence/identity.csv.gz")
        assert not ids.duplicated(["seed", "id"]).any()
        assert ids[ids.in_all_five].chronological.all()
        five = ids[ids.zone.isin(ZONES)].copy()
        evidence = pd.read_csv(OUT / "sequence/intersection.csv").set_index("zone")
        for col in ["in_all_five", "both_orders", "chronological", "swapped"]:
            np.testing.assert_array_equal(
                five.groupby("zone")[col].sum(), evidence.loc[list(ZONES), col]
            )
        yield "simulated_five_histories", points(five)
        for layer, source, dx in [
            ("simulated_six_beds", "crossed", 10),
            ("simulated_twelve_beds_10m", "access", 10),
            ("simulated_twelve_beds_5m", "access", 5),
        ]:
            cells = pd.read_csv(OUT / source / "cells.csv")
            grid = cells[cells.cell_m == dx].reset_index(drop=True)
            x, y = grid.easting_sw_m, grid.northing_sw_m
            squares = sh.box(x.to_numpy(), y.to_numpy(), (x + dx).to_numpy(), (y + dx).to_numpy())
            shares = grid[[k for k in grid if k.endswith("_pct") and k != "common_pct"]]
            assert shares.shape[1] == (6 if source == "crossed" else 12)
            np.testing.assert_allclose(shares.groupby(grid.zone).sum(), 100, atol=1e-6)
            np.testing.assert_allclose(shares.min(axis=1), grid.common_pct, atol=1e-9)
            yield layer, gpd.GeoDataFrame(grid, geometry=squares, crs=CRS)


def deliver(preview=False):
    scenes = ["combined"] if preview else SCENES
    folder = STUDY / "tmp/fielddata" if preview else OUT
    package = folder / "Survey.gpkg"
    zones = zone_layer(preview)
    zones.to_crs(4326).to_file(
        folder / "zones.geojson", driver="GeoJSON", engine="pyogrio", index=False
    )
    rows = []
    for name, layer in [("simulated_zones", zones), *survey_layers(), *simulated(scenes, folder)]:
        assert layer.is_valid.all() and not layer.is_empty.any() and layer.crs.to_epsg() == CRS
        layer.to_file(package, driver="GPKG", layer=name, engine="pyogrio", index=False)
        check = gpd.read_file(package, layer=name)
        assert len(check) == len(layer) and check.crs.to_epsg() == CRS
        assert sh.equals_exact(check.geometry.array, layer.geometry.array, 1e-7).all()
        if name in {"simulated_sections", "simulated_six_beds"} or name.startswith(
            "simulated_twelve_beds"
        ):
            pd.testing.assert_frame_equal(
                pd.DataFrame(layer.drop(columns="geometry")),
                pd.DataFrame(check.drop(columns="geometry")),
                check_dtype=False,
                atol=1e-10,
                rtol=0,
            )
        rows.append(
            {
                "layer": name,
                "features": len(layer),
                "class": "simulation" if name.startswith("simulated") else "evidence",
            }
        )
    with sqlite3.connect(package) as db:
        assert db.execute("pragma integrity_check").fetchone() == ("ok",)
        assert {n for (n,) in db.execute("select table_name from gpkg_contents")} == {
            r["layer"] for r in rows
        }
    result = gpd.read_file(folder / "zones.geojson").to_crs(CRS)
    np.testing.assert_array_equal(result.zone, zones.zone)
    assert sh.hausdorff_distance(result.geometry.array, zones.geometry.array).max() < 0.2
    out = pd.DataFrame(rows)
    out.to_csv(folder / "layers.csv", index=False)
    print(out.to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--preview", action="store_true")
    deliver(p.parse_args().preview)
