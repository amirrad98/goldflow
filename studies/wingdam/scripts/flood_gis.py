"""Export the Wingdam persistence experiment and unsnapped observations for offline GIS."""

import argparse
import itertools
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import geopandas as gpd
import numpy as np
import pandas as pd
import pyogrio
from shapely import LineString, polygons
from shapely.ops import substring

STUDY = Path(__file__).resolve().parents[1]
DEFAULT = STUDY.parents[1] / "outputs/wingdam_cycles"
CRS = "EPSG:3157"
TOL_M = 1e-5


def line_layers(output: Path) -> dict[str, gpd.GeoDataFrame]:
    """Preserve ordered reach geometry, splitting the complete polyline at zone chainages."""
    net = pd.read_csv(STUDY / "derived/network.csv")
    starts = net[["x0", "y0"]].to_numpy()
    ends = net[["x1", "y1"]].to_numpy()
    if not (
        np.array_equal(net.reach, np.arange(193))
        and np.array_equal(net.downstream, np.r_[1:193, -1])
        and np.array_equal(ends[:-1], starts[1:])
    ):
        raise ValueError("Expected a continuous 193-reach Wingdam route")
    route = LineString(np.vstack((starts, ends[-1])))
    segments = [LineString([a, b]) for a, b in zip(starts, ends, strict=True)]
    if not np.allclose([s.length for s in segments], net.length_m, atol=TOL_M, rtol=0):
        raise ValueError("Projected reach lengths disagree with the network")

    reaches = pd.read_csv(output / "by_reach.csv").sort_values("reach", ignore_index=True)
    if not np.array_equal(reaches.reach, net.reach):
        raise ValueError("Require one simulated row per network reach")
    zones = pd.read_csv(output / "zones.csv").sort_values("zone", ignore_index=True)
    start, end = zones.from_m.to_numpy(), zones.to_m.to_numpy()
    if not (
        np.array_equal(zones.zone, np.arange(1, 21))
        and np.all(end > start)
        and np.allclose(np.r_[start, route.length], np.r_[0.0, end], rtol=0, atol=TOL_M)
    ):
        raise ValueError("Zones must partition the entire projected route without gaps or overlaps")
    cuts = np.r_[0.0, start[1:], route.length]
    lines = [substring(route, a, b) for a, b in itertools.pairwise(cuts)]
    if any(a.coords[-1] != b.coords[0] for a, b in itertools.pairwise(lines)) or not np.allclose(
        [line.length for line in lines], end - start, rtol=0, atol=TOL_M
    ):
        raise ValueError("Zone boundaries or projected lengths are inconsistent")
    return {
        "zones": gpd.GeoDataFrame(zones, geometry=lines, crs=CRS),
        "by_reach": gpd.GeoDataFrame(reaches, geometry=segments, crs=CRS),
    }


def geographic_summary(dest, zones, scores=None):
    """A compact WGS84 line layer for readers without a GeoPackage client."""
    frame = zones[["zone", "geometry", "from_m", "to_m"]].copy()
    midpoint = frame.geometry.interpolate(0.5, normalized=True).to_crs(4326)
    frame["lon_mid"] = midpoint.x.round(6)
    frame["lat_mid"] = midpoint.y.round(6)
    if scores is None:
        frame["scope"] = "Reporting boundaries only. No scenario comparison supplied."
    else:
        scores = scores.set_index(["scenario", "day", "zone"])
        for case, label in (("anuga", "reach"), ("paths", "cell"), ("paths_linear", "linear")):
            for day in (35, 105):
                v = scores.xs((case, day), level=["scenario", "day"]).sort_index()
                if not np.array_equal(v.index, frame.zone) or not (v.seeds == 16).all():
                    raise ValueError(f"Expected all study zones and 16 seeds for {case}, day {day}")
                frame[f"{label}_mean_d{day}"] = v.mean_n.to_numpy()
                frame[f"{label}_fraction_d{day}"] = v.pooled_survival.to_numpy()
        frame["scope"] = (
            "Simulated continuous residents from day 2. Assumed release. No grade estimate."
        )
    frame["source"] = "GoldFlow / BC GeoBC and Freshwater Atlas / WSC 08KE004 / BC ARIS 40787"
    data = frame.to_crs(4326).to_json(na="null", drop_id=True, allow_nan=False)
    dest.write_text(data + "\n")
    read = pyogrio.read_dataframe(dest)
    np.testing.assert_array_equal(read.zone, frame.zone)
    if read.crs.to_epsg() != 4326 or not read.to_crs(CRS).geom_equals_exact(frame, 0.05).all():
        raise ValueError("Failed to round-trip the geographic reporting lines")


def write(output: Path) -> Path:
    layers = line_layers(output)
    if (output / "paths/trajectories.npz").is_file():
        # Keep the routed alternative separate from the reference. The points
        # represent idealised grain coordinates, without any jitter for overlap.
        trace = pd.read_csv(output / "paths/zones.csv").merge(
            pd.read_csv(output / "paths/zone_sensitivity.csv"), on="zone", validate="1:1"
        )
        zones = layers["zones"][["zone", "geometry"]].merge(trace, on="zone", validate="1:1")
        layers["zones_2d_routing"] = zones
        residents = pd.read_csv(output / "survivors.csv")
        residents = residents[(residents.routing == "paths") & (residents.day == 35)].reset_index(
            drop=True
        )
        with np.load(output / "paths/trajectories.npz") as t:
            ids = residents.id.to_numpy()
            xy = t["xy"][34, ids]
            residents["same_d105"] = t["remobilizations"][104, ids] == t["remobilizations"][1, ids]
            residents["cell"] = t["cell"][34, ids]
            if not np.isfinite(xy).all() or residents.same_d105.sum() != trace.same_d105_n.sum():
                raise ArithmeticError("Check routed survivor inventory")
        layers["simulated_2d_stays_d35"] = gpd.GeoDataFrame(
            residents, geometry=gpd.points_from_xy(xy[:, 0], xy[:, 1]), crs=CRS
        )
        s = pd.read_csv(output / "paths/segments.csv")
        tracks = []
        for pid, g in s.groupby("id"):
            coords = np.vstack([g[["x0", "y0"]], g[["x1", "y1"]].iloc[-1]])
            if not np.allclose(coords[1:], g[["x1", "y1"]], rtol=0, atol=1e-6):
                raise ValueError("Gap in simulated path")
            tracks.append(
                {
                    "parcel_id": pid,
                    "diameter_mm": g.diameter_mm.iloc[0],
                    "moving_s": (g.t1_s - g.t0_s).sum(),
                    "geometry": LineString(coords),
                }
            )
        layers["simulated_2d_paths"] = gpd.GeoDataFrame(tracks, crs=CRS)
    if (output / "hydraulic_ranks.csv").is_file():
        ranks = pd.read_csv(output / "hydraulic_ranks.csv")
        layers["hydraulic_ranks_d105"] = layers["zones"][["zone", "geometry"]].merge(
            ranks.loc[ranks.day == 105], on="zone", validate="1:1"
        )
    if (output / "spring_summary.csv").is_file():
        z = pd.read_csv(output / "spring_summary.csv")
        layers["spring_comparison_d28"] = layers["zones"][["zone", "geometry"]].merge(
            z, on="zone", validate="1:m"
        )
    for name, filename in (
        ("inventory_changes", "turnover.csv"),
        ("edge_checks_d105", "face_zones.csv"),
        ("width_comparison", "flow/widths_zones.csv"),
        ("scenario_ranks", "stability.csv"),
        ("sample_influence", "site_influence.csv"),
        ("stress_reconstruction", "contour_zones.csv"),
        ("shelter_by_zone", "slot_zones.csv"),
        ("nearby_by_zone", "nearby_zones.csv"),
        ("gauge_sensitivity", "gauge_zones.csv"),
    ):
        if (output / filename).is_file():
            layers[name] = layers["zones"][["zone", "geometry"]].merge(
                pd.read_csv(output / filename), on="zone", validate="1:m"
            )
    if (output / "nearby_stations.csv").is_file():
        t = pd.read_csv(output / "nearby_stations.csv")
        layers["nearby_centres"] = gpd.GeoDataFrame(
            t, geometry=gpd.points_from_xy(t.x_m, t.y_m), crs=CRS
        )
    if (output / "slot_cells.csv").is_file():
        conditional = pd.read_csv(output / "slot_cells.csv")
        with np.load(output / "flow/cells.npz") as mesh:
            if str(mesh["crs"]) != CRS:
                raise ValueError("Check conditional shelter CRS")
            vertices = mesh["origin"] + mesh["xy"]
            patches = polygons(vertices[mesh["cells"][conditional.cell]])
        layer = gpd.GeoDataFrame(conditional, geometry=patches, crs=CRS)
        np.testing.assert_allclose(layer.area, layer.area_m2, rtol=1e-7)
        layers["conditional_shelter_only"] = layer
    if (output / "face_residents.csv").is_file():
        held = pd.read_csv(output / "face_residents.csv")
        layers["simulated_stays_d105"] = gpd.GeoDataFrame(
            held, geometry=gpd.points_from_xy(held.x_m, held.y_m), crs=CRS
        )
    samples = pd.read_csv(STUDY / "bed_evidence/channel_samples.csv")
    gauge = pd.DataFrame([json.loads((STUDY / "derived/gauge.json").read_text())])
    if len(samples) != 6 or samples.sample_id.nunique() != 6:
        raise ValueError("Expected six distinct field samples")
    for name, points in (("channel_samples", samples), ("gauge", gauge)):
        if set(points.crs) != {CRS} or not np.isfinite(points[["x", "y"]].to_numpy()).all():
            raise ValueError(f"Invalid projected coordinates in {name}")
        layers[name] = gpd.GeoDataFrame(
            points, geometry=gpd.points_from_xy(points.x, points.y), crs=CRS
        )
    target = output / "Persistence.gpkg"
    with TemporaryDirectory(dir=output) as tmp:
        stage = Path(tmp) / target.name
        geo = Path(tmp) / "zones.geojson"
        geographic_summary(geo, layers["zones"], layers.get("scenario_ranks"))
        for name, layer in layers.items():
            if not layer.is_valid.all() or layer.is_empty.any():
                raise ValueError(f"Invalid geometry in {name}")
            pyogrio.write_dataframe(layer, stage, layer=name, driver="GPKG")
        for name, layer in layers.items():
            copy = pyogrio.read_dataframe(stage, layer=name)
            if copy.crs.to_epsg() != 3157 or not copy.geom_equals_exact(layer, 0).all():
                raise ValueError(f"Geometry or CRS changed in {name}")
            pd.testing.assert_frame_equal(
                copy.drop(columns="geometry"),
                layer.drop(columns="geometry"),
                check_dtype=False,
                check_exact=True,
            )
        stage.replace(target)
        geo.replace(output / geo.name)
    print(target, {name: len(layer) for name, layer in layers.items()})
    return target


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT)
    write(parser.parse_args().output.resolve())
