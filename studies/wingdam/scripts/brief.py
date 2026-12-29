"""Build a standalone study report from the measured inputs and GoldFlow CSV/NPZ files."""

from __future__ import annotations

import argparse
import json
from base64 import b64encode
from io import BytesIO
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from PIL import Image
from scipy.ndimage import distance_transform_edt, gaussian_filter
from shapely.geometry import LineString, Point, shape

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "derived"
DEFAULT = ROOT.parents[1] / "outputs" / "wingdam_lightning"
SAMPLE = 250


def encode(data):
    return b64encode(data).decode("ascii")


def relief():
    """Multiscale diffuse hillshade. Only the display copy is filled across small gaps."""
    with rasterio.open(DATA / "elevation.tif") as ds:
        elev = ds.read(1, masked=True).astype("float32")
        bounds = list(ds.bounds)
    nodata = np.ma.getmaskarray(elev)
    z = elev.data[
        tuple(distance_transform_edt(nodata, return_distances=False, return_indices=True))
    ]
    intensity = np.zeros_like(z)
    for sigma, weight in [(1.6, 0.57), (8, 0.30), (26, 0.13)]:
        a = gaussian_filter(z, sigma)
        dy, dx = np.gradient(a)
        intensity += weight * (1 + 1.35 * (dx + dy)) / np.sqrt(1 + 2.7 * (dx**2 + dy**2))
    stops = [920, 965, 1040, 1120, 1260, 1370]
    colors = np.array(
        [
            [179, 199, 181],
            [192, 209, 188],
            [212, 217, 190],
            [226, 219, 188],
            [244, 231, 205],
            [252, 249, 232],
        ]
    )
    rgb = np.stack([np.interp(z, stops, c) for c in colors.T], axis=-1)
    # Thin 25 m contour lines over the shaded image.
    smooth = gaussian_filter(z, 2.0)
    weight = np.maximum(0, 1 - np.abs((smooth + 12.5) % 25 - 12.5) / 1.5)
    rgb += ((intensity - 0.87) * 57 - 22 * weight)[..., None]
    rgb[nodata] = [159, 190, 192]
    io = BytesIO()
    Image.fromarray(np.clip(rgb, 0, 255).astype("uint8")).resize(
        (1113, 1680), Image.Resampling.LANCZOS
    ).save(io, "JPEG", quality=89)
    return bounds, encode(io.getvalue())


def rows(df):
    return json.loads(df.to_json(orient="records", double_precision=7))


def encoded_motion(root, label, grains):
    folder = root / "scenarios" / label
    parcels = pd.read_csv(folder / "particles.csv")
    idx = np.concatenate(
        [
            parcels.loc[np.isclose(parcels.diameter_m, mm * 0.001)]
            .id.iloc[: SAMPLE // 5]
            .to_numpy()
            for mm in grains
        ]
    )
    # Equal sample per size, quantized to 0.1 m for this view only.
    with np.load(folder / "trajectories.npz", allow_pickle=False) as run:
        local = (run["xy"][:, idx] - np.array([568750, 5876900])) * 10
        assert local.min() >= 0 and local.max() < 65535
        return {
            "n": len(idx),
            "times": run["times_s"].astype(int).tolist(),
            "xy": encode(np.rint(local).astype("<u2").tobytes()),
            "states": encode(run["states"][:, idx].astype("uint8").tobytes()),
        }


def build(root):
    bounds, jpeg = relief()
    d = {"bounds": bounds, "relief": jpeg, "log": [], "cases": []}
    for key in ("geology", "fwa", "faults"):
        original = json.loads((DATA / (key + ".json")).read_text())["features"]
        lines = []
        for feat in original:
            g = shape(feat["geometry"]).simplify(0.75)
            for part in getattr(g, "geoms", [g]):
                coords = part.exterior.coords if part.geom_type == "Polygon" else part.coords
                lines.append(
                    {
                        "name": feat["properties"].get(
                            "GEOLOGY_UNIT_CODE", feat["properties"].get("GNIS_NAME")
                        ),
                        "path": np.round(np.asarray(coords), 1).tolist(),
                    }
                )
        d[key] = lines
    d["station"] = json.loads((DATA / "gauge.json").read_text())
    d["profile"] = rows(
        pd.read_csv(DATA / "magnetic_profile.csv")[["x", "y", "value", "distance_m"]]
    )
    d["stations"] = rows(pd.read_csv(DATA / "field_stations_2023.csv"))
    d["air"] = (
        pd.read_csv(DATA / "aeromagnetic_2020.csv")[["x", "y", "value"]].round(1).values.tolist()
    )
    d["uav"] = pd.read_csv(DATA / "uav_south.csv")[["x", "y"]].round(1).values.tolist()
    net = pd.read_csv(DATA / "network.csv")
    d["network"] = rows(
        net[
            [
                "x0",
                "y0",
                "x1",
                "y1",
                "smoothed_z0_m",
                "width_m",
                "slope",
                "station_start_m",
                "station_end_m",
            ]
        ]
    )
    channel = LineString(np.vstack([net[["x0", "y0"]].values, net[["x1", "y1"]].values[-1]]))
    intervals = pd.read_csv(DATA / "logs.csv")
    for hole in rows(pd.read_csv(DATA / "collars.csv")):
        point = Point(hole["x"], hole["y"])
        hole["offset"] = round(channel.distance(point), 1)
        hole["station"] = round(channel.project(point), 1)
        hole["log"] = intervals[intervals.id == hole["id"]][
            ["top_m", "bottom_m", "lithology"]
        ].values.tolist()
        d["log"].append(hole)
    daily = pd.read_csv(root / "daily_replay.csv")
    d["windows"] = [rows(group) for _, group in daily.groupby(daily.date.str[:4])]
    sizes = pd.read_csv(root / "by_diameter.csv")
    space = pd.read_csv(root / "by_reach.csv")
    sensitivity = pd.read_csv(root / "sensitivity_summary.csv")
    extended = pd.read_csv(root / "retention_through_time.csv")
    after = extended.loc[extended.t_seconds == 14400]
    np.testing.assert_array_equal(after.hour1_rested_count, after.hour1_rested_now_exited)
    d["restCohort"] = int(after.hour1_rested_count.sum())
    reach_counts = pd.read_csv(root / "sensitivity_reaches.csv")
    chainage = (net.station_start_m + net.station_end_m).to_numpy() / 2
    bands = (chainage // 100).astype(int)
    table = []
    for (key, label), group in reach_counts.groupby(["test", "scenario"], sort=False):
        totals = group[[f"reach_{i}" for i in net.reach]].sum(axis=0).to_numpy()
        band_mass = np.bincount(bands, weights=totals)
        for j, count in enumerate(band_mass):
            table.append(
                {
                    "test": key,
                    "scenario": label,
                    "from_m": 100 * j,
                    "to_m": min(100 * (j + 1), net.station_end_m.iloc[-1]),
                    "mean_rest_after_motion_g": count * 0.2 / len(group),
                }
            )
    by_band = pd.DataFrame(table)
    by_band.to_csv(root / "sensitivity_bands.csv", index=False)
    for row in rows(pd.read_csv(root / "transport_budget.csv")):
        name = row["scenario"]
        grains = sizes[sizes.scenario == name]
        row["grain"] = rows(grains)
        row["space"] = rows(
            space.loc[
                space.scenario == name,
                [
                    "depth_m",
                    "velocity_m_s",
                    "shear_pa",
                    "after_motion_count",
                    "deposition_events",
                    "remobilization_events",
                ],
            ]
        )
        row["sensitivity"] = rows(sensitivity[sensitivity.scenario == name])
        for setting in row["sensitivity"]:
            y = by_band.loc[(by_band.test == setting["test"]) & (by_band.scenario == name)]
            amount = y.mean_rest_after_motion_g
            assert np.isclose(amount.sum() / 1000, setting["rest_after_motion_mean"], atol=1e-6)
            setting["peak"] = int(y.loc[amount.idxmax(), "from_m"]) if amount.sum() > 0 else None
        interval = extended[(extended.scenario == name) & (extended.seed == 42026)]
        row["extended"] = rows(interval[(interval.t_seconds > 0) & (interval.t_seconds % 900 == 0)])
        row["clearMinutes"] = float(
            interval.loc[
                (interval.t_seconds >= 3600)
                & (interval.hour1_rested_now_exited == interval.hour1_rested_count),
                "t_seconds",
            ].min()
            / 60
        )
        row["motion"] = encoded_motion(root, name, grains.mm)
        d["cases"].append(row)
    template = Path(__file__).with_name("study.html").read_text()
    out = root / "Lightning_Creek.html"
    out.write_text(
        template.replace(
            "/*DATA*/null",
            json.dumps(d, ensure_ascii=False, allow_nan=False, separators=(",", ":")).replace(
                "<", r"\u003c"
            ),
        )
    )
    print(out, "%.2f MB" % (out.stat().st_size / 1e6))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=DEFAULT)
    build(parser.parse_args().output.resolve())
