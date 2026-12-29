"""Create an offline, georeferenced viewer of actual simulated stops and travel segments."""

import argparse
import json
from base64 import b64encode
from io import BytesIO

import numpy as np
import pandas as pd
import rasterio
import shapely as sh
from paired import CASES, HERE, METHODS, OUT, SCENES, SEEDS, STUDY, ZONES, methods
from PIL import Image
from rasterio.windows import from_bounds
from scipy.ndimage import distance_transform_edt, gaussian_filter
from scripts.brief import relief as overview
from sequence import ACCESS, ACCESS_STEPS, BEDS, CROSSED, REFERENCE
from terrain.catalog import route_and_zones

SIZES = np.array([0.05, 0.1, 0.5, 1.0, 3.0])
BASE = STUDY / "derived"
ROUTE, PARTS = route_and_zones()

EXTENT = (284, 168)


def packed(a, dtype):
    dt = np.dtype(dtype)
    if dt.kind in "ui":
        a = np.rint(a)
        if a.size and (a.min() < np.iinfo(dt).min or a.max() > np.iinfo(dt).max):
            raise ValueError("Packed value outside range")
    return b64encode(np.asarray(a, dtype=dt).tobytes()).decode("ascii")


def image_data(image, format="JPEG", **kwargs):
    buf = BytesIO()
    image.save(buf, format=format, **kwargs)
    mime = "image/" + format.lower()
    return "data:" + mime + ";base64," + b64encode(buf.getvalue()).decode("ascii")


def terrain_rect(zone):
    a, b, c, d = PARTS[zone].bounds
    x, y = round((a + c) / 2), round((b + d) / 2)
    w, h = EXTENT
    return [x - w // 2, y - h // 2, x + w // 2, y + h // 2]


def hillshade(bounds):
    """Use a consistent north-up 1 m DEM, with five-metre intermediate contours."""
    with rasterio.open(BASE / "elevation.tif") as ds:
        left, bot, right, top = bounds
        win = from_bounds(left - 20, bot - 20, right + 20, top + 20, ds.transform)
        z = ds.read(1, window=win, masked=True).astype(float)
        missing = np.ma.getmaskarray(z)
        if missing[20:-20, 20:-20].any():
            raise ValueError("Map includes missing elevations")
        # Only outside the displayed rectangle, pad the hillshade filter at the tile edge.
        z = z.data[
            tuple(distance_transform_edt(missing, return_distances=False, return_indices=True))
        ]
    shade = np.zeros_like(z)
    for sigma, w in [(1, 0.6), (3, 0.25), (11, 0.15)]:
        dy, dx = np.gradient(gaussian_filter(z, sigma))
        shade += w * (1 + 1.8 * (dx + dy)) / np.sqrt(1 + 3.24 * (dx * dx + dy * dy))
    # Hypsometric relief, elevations relative to the low part of this map.
    height = z - np.quantile(z, 0.025)
    colors = np.array(
        [
            [199, 215, 194],
            [195, 211, 184],
            [211, 215, 182],
            [227, 220, 191],
            [235, 225, 207],
            [249, 246, 235],
        ]
    )
    rgb = np.dstack([np.interp(height, [0, 3, 10, 24, 42, 80], channel) for channel in colors.T])
    rgb = rgb + 52 * (shade[:, :, None] - 0.85)
    # Fade contours in flat water-prone areas.
    zs = gaussian_filter(z, 1.6)
    slope = np.hypot(*np.gradient(zs))
    line = 1 - np.clip(abs((zs + 2.5) % 5 - 2.5) / np.maximum(slope * 0.88, 0.001), 0, 1)
    rgb -= (line * np.clip(slope / 0.1, 0, 1))[:, :, None] * 30
    rgb = rgb[20:-20, 20:-20]
    return np.uint8(np.clip(rgb, 0, 255))


def coordinate_route():
    d = np.linspace(0, ROUTE.length, 1201)
    return np.round(sh.get_coordinates(sh.line_interpolate_point(ROUTE, d)), 2).tolist()


def geometry():
    obs = pd.read_csv(HERE / "gravel/observations.csv")
    pic = pd.read_csv(HERE / "rock/technical.csv")
    sonic = pd.read_csv(HERE / "water/seismic_crossing.csv")
    hist = pd.read_csv(HERE / "water/historical_location_check.csv").query(
        "method=='five workings marks'"
    )
    result = {}
    for zone, line in PARTS.items():
        rect = terrain_rect(zone)
        entries = []
        for row in pic.loc[pic.zone == zone].itertuples():
            data = [
                row.x_m + row.ux * row.start_offset_m,
                row.y_m + row.uy * row.start_offset_m,
                row.x_m + row.ux * row.end_offset_m,
                row.y_m + row.uy * row.end_offset_m,
                row.optical_span_m,
            ]
            entries.append(np.round(data, 3).tolist())
        assert len(entries) == 6
        mid = line.length / 2
        origin = sh.get_coordinates(line.interpolate(mid))[0]
        tangent = sh.get_coordinates(line.interpolate([mid - 4, mid + 4]))
        dx, dy = tangent[1] - tangent[0]
        normal = np.array([dy, -dx]) / np.hypot(dx, dy)
        if normal[1] < 0:
            normal *= -1
        result[zone] = {
            "divider": [list(origin - normal * 20), list(origin + normal * 27)],
            "bounds": rect,
            "line": sh.get_coordinates(line).round(3).tolist(),
            "image": image_data(Image.fromarray(hillshade(rect)), quality=97, subsampling=0),
            "photos": entries,
            "flow": {},
            "population": {},
        }
    return {
        "route": coordinate_route(),
        "length": ROUTE.length,
        "zones": result,
        "gravel": obs[["sample_id", "x", "y", "station_m"]].values.tolist(),
        "seismic": sonic[["east_m", "north_m"]].values.tolist(),
        "archive": hist[["section", "east_m", "north_m"]].values.tolist(),
    }


def water(geo, scene):
    path = OUT / "flow" / ("cells.npz" if scene == "combined" else scene + "_cells.npz")
    with np.load(path) as f:
        xy = (f["xy"] + f["origin"])[f["cells"]]
        wet = f["active"]
        depth = f["h"]
        shear = f["tau"]
        q = f["q"]
    geo.setdefault("q", {})[scene] = q.tolist()
    for data in geo["zones"].values():
        rect = data["bounds"]
        use = wet.any(axis=0) & sh.intersects(sh.polygons(xy), sh.box(*rect))
        tri = xy[use, :, :] - np.array([rect[0], rect[1]])
        h = np.where(wet[:, use], depth[:, use], 0)
        stress = np.where(wet[:, use], shear[:, use], 0)
        data["flow"][scene] = {
            "n": int(use.sum()),
            "xy": packed(tri * 100, "<i2"),
            "h": packed(h * 1000, "<u2"),
            "t": packed(stress * 10, "<u2"),
        }


def population(geo, scene, method, access_pct=None):
    folder = OUT / ("sequence" if scene == "chronological" else "runs") / scene / method
    if access_pct is not None:
        assert method == "linear" and scene in BEDS
        scene = f"{scene}_{access_pct}"
        folder = ACCESS / scene
    elif scene in CROSSED and scene != REFERENCE:
        assert method == "linear"
        folder = OUT / "crossed" / scene
    with np.load(folder / "residents.npz") as f:
        d = pd.DataFrame(dict(f))
    assert d.seed.nunique() == SEEDS
    d["size_id"] = np.searchsorted(SIZES, d.diameter_mm)
    np.testing.assert_allclose(SIZES[d.size_id], d.diameter_mm)
    ledger = pd.read_csv(folder / "ledger.csv")
    d["last"] = d.first_restart_day.replace(0, 106) - 1
    d["history_count"] = 0
    if scene == "chronological" and method == "linear":
        same = pd.read_csv(OUT / "sequence/identity.csv.gz")
        for field in ["seed", "id", "zone", "diameter_mm", "chronological"]:
            np.testing.assert_array_equal(
                same[field], d["held_d105" if field == "chronological" else field]
            )
        trials = ["chronological", "swapped", "two_large", "two_small", "repeated1938"]
        d["history_count"] = same[trials].sum(axis=1).astype(int)
        np.testing.assert_array_equal(d.history_count == 5, same.in_all_five)
    # All 20 zones, all sizes, 104 daily counts from day 2 onward, as integer sums.
    hist = np.zeros((20, len(SIZES), 104), np.int32)
    np.add.at(hist, (d.zone - 1, d.size_id, d["last"] - 2), 1)
    held = hist[:, :, ::-1].cumsum(axis=2)[:, :, ::-1]
    np.testing.assert_array_equal(
        held.sum(axis=(0, 1)), ledger.query("day>=2").groupby("day").persistent_n.sum()
    )
    for z in ZONES:
        part = d[d.zone == z]
        rect = geo["zones"][z]["bounds"]
        x = np.round((part.x_m - rect[0]) * 100)
        y = np.round((part.y_m - rect[1]) * 100)
        if not (x.between(0, 100 * EXTENT[0]).all() and y.between(0, 100 * EXTENT[1]).all()):
            raise ValueError("Focus parcel lies outside the drawn map")
        coords = np.stack(
            [
                part.seed - 42026,
                part.id,
                x,
                y,
                part.size_id,
                part["last"],
                part.station_m * 10,
                part.anchor_cover_m * 1000,
                *[part[f"cover_d{day}_m"].fillna(-0.001) * 1000 for day in (35, 70, 105)],
                part.history_count,
                # Assign before rounding station for the map readout.
                part.station_m >= (z - 0.5) * (ROUTE.length / 20),
            ],
            axis=1,
        )
        geo["zones"][z]["population"][scene + "_" + method] = packed(coords, "<i2")
    return packed(held, "<u2")


def movements():
    folder = OUT / "runs/combined/linear"
    data = pd.read_csv(folder / "segments.csv")
    with np.load(folder / "trajectories.npz") as f:
        state = f["states"][-1]
        released = f["release_s"]
        totals = f["distance_m"][-1]
        duration = f["motion_s"]
    bounds, image = overview()
    tracks = []
    for idx, g in data.groupby("id"):
        # Follow only the recorded mobile segments. Long stops are displayed as time
        # jumps, never animated as fictitious slow travel between daily snapshots.
        raw = g[["x0", "y0", "x1", "y1"]].to_numpy()
        raw -= np.tile(bounds[:2], 2)
        np.testing.assert_allclose(
            np.linalg.norm(raw[:, :2] - raw[:, 2:], axis=1).sum(), totals[idx], atol=1e-5
        )
        tracks.append(
            {
                "id": int(idx),
                "mm": g.diameter_mm.iloc[0],
                "begin": released[idx],
                "state": int(state[idx]),
                "distance": totals[idx],
                "duration": duration[idx],
                "xy": packed(raw, "<f4"),
                "time": packed(g[["t0_s", "t1_s"]], "<f8"),
                "mode": packed(g.state, "u1"),
            }
        )
    return {"bounds": bounds, "bg": "data:image/jpeg;base64," + image, "tracks": tracks}


def comparisons(preview):
    rows = []
    for case, d in CASES.items():
        for method in methods(case):
            folder = OUT / "runs" / case / method
            if preview and not (folder / "experiment.json").exists():
                continue
            data = pd.read_csv(folder / "zones_by_seed.csv")
            end = 28 if case.startswith("early") else 105
            values = {}
            for day in sorted({end, 28}):
                name = f"same_d{day}_n"
                t = data.groupby("zone")
                held = t[name].mean()
                rank = held.rank(method="min", ascending=False).where(held > 0)
                values[day] = (
                    pd.DataFrame(
                        {
                            "held": held,
                            "start": t.anchor_n.mean(),
                            "rank": rank,
                            "low": t[name].min(),
                            "high": t[name].max(),
                        }
                    )
                    .fillna(0)
                    .values.tolist()
                )
            rows.append(
                {"key": case, "title": d.label, "method": method, "year": d.year, "values": values}
            )
    return rows


def bank_stats():
    data = pd.read_csv(OUT / "observations/bank_residence.csv")
    subset = data[data.cohort == "terrain_combined"].copy()
    sections = pd.read_csv(HERE / "banks/sections.csv")
    subset["median_m"] = subset.zone.map(sections.groupby("zone").bank_span_m.median())
    assert set(subset.zone) == set(ZONES) and len(subset) == 2
    return subset.to_dict("records")


def starting_conditions():
    table = pd.read_csv(OUT / "june1987/arrival.csv")
    d = table[table.zone.isin(ZONES)]
    if len(d) != 12 or d.duplicated(["start", "surface", "zone"]).any():
        raise ValueError("Missing or duplicated release conditions")
    return d[["surface", "start", "zone", "d2", "d37", "d72", "d107"]].to_dict("records")


def build(preview=False):
    scenes = ["combined"] if preview else SCENES
    geo = geometry()
    flow = {}
    static = {}
    if not preview:
        static["Evidence"] = image_data(
            Image.open(OUT / "Evidence.png").convert("RGB"), quality=93, subsampling=0
        )
    for name, artifact in [
        ("gravel", "gravel/Gravel.png"),
        ("rock", "rock/Rock.png"),
        ("boundary", "boundary/Boundary.png"),
        ("gauging", "gauging/locator.png"),
    ]:
        image = Image.open(HERE / artifact).convert("RGB")
        image.thumbnail((1900, 1700), Image.Resampling.LANCZOS)
        static[name] = image_data(image, quality=92, subsampling=0)
    for name in [
        "Crossing",
        "Water",
        "Comparison",
        "Events",
        "Histories",
        "Beds",
        "Quarters",
        "Access",
        "Scales",
        "Banks",
        "Cover",
        "Grains",
        "Agreement",
        "Release",
    ]:
        if not preview or (OUT / f"{name}.png").exists():
            image = Image.open(OUT / f"{name}.png").convert("RGB")
            static[name] = image_data(image, quality=93, subsampling=0)
    values = {}
    for scene in scenes:
        water(geo, scene)
        d = pd.read_csv(OUT / f"runs/{scene}/reach/daily.csv", keep_default_na=False).head(35)
        flow[scene] = d[["forcing_date", "q_m3_s", "flag"]].values.tolist()
        np.testing.assert_array_equal(np.unique(d.q_m3_s), geo["q"][scene])
        for m in METHODS:
            values[scene + "_" + m] = population(geo, scene, m)
    if not preview:
        for y in (1938, 1940):
            k = f"relief{y}"
            water(geo, k)
            flow[k] = flow[f"aligned{y}"]
            np.testing.assert_array_equal(geo["q"][k], geo["q"][f"aligned{y}"])
        assert flow["combined"] == flow["relief"]
        for bed in BEDS:
            for pct in ACCESS_STEPS:
                values[f"{bed}_{pct}_linear"] = population(geo, bed, "linear", pct)
        for name in CROSSED:
            if name == REFERENCE:
                continue
            values[name + "_linear"] = population(geo, name, "linear")
        for m in METHODS:
            values["chronological_" + m] = population(geo, "chronological", m)
            sequence = pd.read_csv(
                OUT / "sequence/chronological" / m / "daily.csv", keep_default_na=False
            )
            assert (
                sequence[["forcing_date", "q_m3_s", "flag"]].values.tolist()
                == flow["aligned1938"] + flow["combined"] + flow["aligned1940"]
            )
    return {
        "preview": preview,
        "geometry": geo,
        "flow": flow,
        "sizes": SIZES.tolist(),
        "members": SEEDS,
        "counts": values,
        "motion": movements(),
        "checks": comparisons(preview),
        "sections": None
        if preview
        else json.loads((OUT / "observations/cross_sections.json").read_text()),
        "arrival": [] if preview else starting_conditions(),
        "banks": [] if preview else bank_stats(),
        "evidence": static,
    }


def render(output, data):
    template = (HERE / "viewer.html").read_text()
    js = (
        (HERE / "viewer.js").read_text().replace("/*SECTIONS*/", (HERE / "sections.js").read_text())
    )
    raw = json.dumps(data, separators=(",", ":"), ensure_ascii=False, allow_nan=False).replace(
        "</", "<\\/"
    )
    output.write_text(template.replace("/*APPLICATION*/", js).replace("/*DATA*/", raw))
    print(output.name, output.stat().st_size)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--preview", action="store_true")
    p.add_argument(
        "--cached", action="store_true", help="Layout development with the last local data export"
    )
    arg = p.parse_args()
    tmp = STUDY / "tmp/fielddata"
    if arg.cached:
        data = json.loads((tmp / "viewer.json").read_text())
    else:
        data = build(arg.preview)
        if tmp.exists():
            (tmp / "viewer.json").write_text(json.dumps(data, allow_nan=False))
    output = tmp / "Survey.html" if data["preview"] else OUT / "Survey.html"
    render(output, data)
