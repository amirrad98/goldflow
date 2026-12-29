"""Assemble projected study layers for inspection in QGIS, without interpolating the survey data."""

import argparse
import json
import tempfile
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import pyogrio
from shapely.geometry import LineString, shape

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "derived"
CRS = "EPSG:3157"
DEFAULT = ROOT.parents[1] / "outputs" / "wingdam_lightning"


def write(output):
    target = output / "Lightning_Creek.gpkg"
    sizes = {}

    def layer(name, df, geometry):
        item = gpd.GeoDataFrame(df, geometry=geometry, crs=CRS)
        if not item.geometry.is_valid.all():
            raise ValueError("Invalid geometry in " + name)
        item.to_file(stage, layer=name, driver="GPKG", engine="pyogrio", index=False)
        sizes[name] = len(df)

    with tempfile.TemporaryDirectory(dir=output) as tmp:
        stage = Path(tmp) / target.name
        for key in ("geology", "faults", "fwa", "fwarivers"):
            d = json.loads((DATA / f"{key}.json").read_text())
            assert d["crs"] == CRS
            layer(
                key,
                pd.DataFrame(f["properties"] for f in d["features"]),
                [shape(f["geometry"]) for f in d["features"]],
            )
        for key in (
            "magnetic_profile",
            "uav_south",
            "aeromagnetic_2020",
            "collars",
            "field_stations_2023",
            "gauge",
        ):
            df = (
                pd.DataFrame([json.loads((DATA / "gauge.json").read_text())])
                if key == "gauge"
                else pd.read_csv(DATA / f"{key}.csv")
            )
            if "value" in df.columns:
                df = df.rename(columns={"value": "tmi_nt"})
            if key == "magnetic_profile":
                df = df.rename(columns={"tmi_nt": "normalized_nt_approx"})
            layer(key, df, gpd.points_from_xy(df.x, df.y))
        network = pd.read_csv(DATA / "network.csv")
        segments = [LineString([(r.x0, r.y0), (r.x1, r.y1)]) for r in network.itertuples()]
        layer("channel", network, segments)
        table = pd.read_csv(output / "by_reach.csv")
        for label, group in table.groupby("scenario"):
            data = network[["reach", "slope", "width_m", "manning_n"]].merge(
                group, on="reach", validate="1:1"
            )
            assert np.array_equal(data.reach.values, network.reach.values)
            layer("simulation_" + label, data, segments)
        for name, n in sizes.items():
            out = pyogrio.read_info(stage, layer=name)
            assert out["features"] == n and out["crs"] == CRS
        stage.replace(target)
    print(target, len(sizes), "layers", sum(sizes.values()), "features")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--output", type=Path, default=DEFAULT)
    write(p.parse_args().output.resolve())
