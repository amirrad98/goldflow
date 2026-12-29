"""Package actual simulated counts, field observations and 2-D water cells in one offline viewer."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
import shapely
from brief import encode, relief, rows
from neighbourhoods import CASES, DAYS, RADII, bands
from pyproj import Transformer
from stability import extra_trials

from goldflow.particles import critical_shear

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT.parents[1] / "outputs" / "wingdam_cycles"


def packed(x, dtype="<i2"):
    a = np.rint(x)
    if a.min() < np.iinfo(dtype).min or a.max() > np.iinfo(dtype).max:
        raise ValueError("Display array out of range")
    return encode(a.astype(dtype).tobytes())


def nearby(folder, bounds):
    """Sparse 5 m display lattice with exact integer totals over 16 releases."""
    result = {}
    zonal = pd.read_csv(folder / "nearby_zones.csv")
    with rasterio.open(folder / "Nearby.tif") as f:
        np.testing.assert_allclose(f.bounds, bounds, rtol=0, atol=1e-6)
        expected = [
            bands(day, r) + key
            for r in RADII
            for day in DAYS
            for key in (*CASES, "minimum", "maximum")
        ]
        if list(f.descriptions) != expected or len(CASES) != 8:
            raise ValueError("Expected all eight matched direct routing calculations")
        if f.crs.to_epsg() != 3157 or f.res != (5, 5):
            raise ValueError("Invalid footprint registration")
        for day in DAYS:
            for r in RADII:
                tab = zonal[(zonal.day == day) & (zonal.radius_m == r)].sort_values("zone")
                np.testing.assert_array_equal(tab.zone, np.arange(1, 21))
                indices = [
                    f.descriptions.index(bands(day, r) + k) + 1 for k in ("minimum", "maximum")
                ]
                lo, hi = f.read(indices).reshape(2, -1)
                np.testing.assert_array_equal(lo == f.nodata, hi == f.nodata)
                valid = np.flatnonzero(lo != f.nodata)
                if np.any(lo[valid] > hi[valid]) or not np.all(lo[valid] >= 0):
                    raise ValueError("Invalid range of mean counts")
                raw = np.column_stack([valid, 16 * lo[valid], 16 * hi[valid]])
                np.testing.assert_array_equal(raw, raw.astype("<i4"))
                result[f"{day}_{r:g}"] = {
                    "cols": f.width,
                    "rows": f.height,
                    "raw": encode(raw.astype("<i4").tobytes()),
                    "scale": float(max(5, 5 * np.ceil(lo.max() / 5))),
                    "zonal": rows(tab),
                }
    return result


def cells(folder, line, stations):
    with np.load(folder / "flow/cells.npz") as f:
        m = dict(f)
    xy = m["xy"] + m["origin"]
    faces = m["cells"]
    inside = (m["s"] >= 0) & (m["s"] < m["length"])
    k = inside & m["active"].any(axis=0)
    q = m["q"]
    h = m["h"][:, k]
    h = np.where(m["active"][:, k], h, 0.0)
    u = np.where(h > 0.02, m["hu"][:, k] / np.maximum(h, 0.02), 0)
    v = np.where(h > 0.02, m["hv"][:, k] / np.maximum(h, 0.02), 0)
    # Cell identity reused across flows. Retain local metres to decimetre precision.
    ids, tri = np.unique(faces[k].ravel(), return_inverse=True)
    vertices = xy[ids] - m["origin"]
    if len(vertices) >= 65535:
        raise ValueError("Mesh display needs wider vertex indices")
    # Sections at the midpoint of each reporting band. Use the same triangles as the map.
    tree = shapely.STRtree(shapely.polygons(xy[faces]))
    lookup = np.full(len(faces), -1, int)
    lookup[k] = np.arange(k.sum())
    # Restrict fixed-location comparisons to the same continuously connected
    # footprint across all discharges. Keep the archived stresses unrounded.
    shelter = pd.read_csv(
        folder / "slot_cells.csv", converters={"peak_pa": float, "linear_peak_pa": float}
    )
    indices = lookup[shelter.cell]
    if (indices < 0).any() or not shelter.cell.is_unique:
        raise ValueError("Conditional shelter cells do not match the water mesh")
    np.testing.assert_array_equal(shelter.peak_pa, m["tau"][:, shelter.cell].max(axis=0))
    observations = shelter.assign(index=indices)[
        [
            "index",
            "zone",
            "area_m2",
            "peak_pa",
            "peak_q_m3_s",
            "linear_peak_pa",
            "linear_peak_q_m3_s",
        ]
    ]
    sections = []
    for s in (np.arange(20) + 0.5) * stations[-1] / 20:
        direction = (
            np.asarray(line.interpolate(s + 7.5).coords[0]) - line.interpolate(s - 7.5).coords[0]
        )
        right = direction[::-1] * [1, -1] / np.linalg.norm(direction)
        sites = np.array(line.interpolate(s).coords[0]) + np.arange(-45, 46)[:, None] * right
        ii, jj = tree.query(shapely.points(sites), predicate="intersects")
        if len(np.unique(ii)) != len(sites):
            raise ValueError("Incomplete cross-section support")
        cell = np.zeros(len(sites), int)
        cell[ii] = jj
        sections.append(
            {
                "ends": sites[[0, -1]].round(3).tolist(),
                "bed": m["z"][cell].round(3).tolist(),
                "idx": lookup[cell].tolist(),
            }
        )
    return {
        "origin": m["origin"].tolist(),
        "q": q.tolist(),
        "n": int(k.sum()),
        "vertices": packed(vertices * 10, "<u2"),
        "tri": packed(tri, "<u2"),
        "s": packed(m["s"][k] * 10, "<u2"),
        "shelter": observations.to_numpy().tolist(),
        "shelterZones": rows(pd.read_csv(folder / "slot_zones.csv")),
        "h": packed(h * 1000, "<u2"),
        "u": packed(u * 100),
        "v": packed(v * 100),
        "tau": packed(np.where(h > 0.02, m["tau"][:, k], 0) * 10, "<u2"),
        "mobile": encode(
            np.packbits(m["tau"][:, k] > critical_shear(0.003, 19320), bitorder="little").tobytes()
        ),
        "sections": sections,
        "audit": rows(pd.read_csv(folder / "flow/main_audit.csv")),
    }


def multipliers(folder):
    s = pd.read_csv(folder / "sensitivity.csv")
    z = pd.read_csv(folder / "zone_sensitivity.csv")
    result = {}
    for item in rows(s):
        key = item.pop("scenario")
        part = z.loc[z.scenario == key].sort_values("zone")
        for d in [35, 105]:
            item[f"v{d}"] = part[f"mean_d{d}_n"].tolist()
        result[key] = item
    # This independent routing experiment has a different day-two population.
    routes = pd.read_csv(folder / "paths/trials.csv")
    spatial = pd.read_csv(folder / "paths/zone_sensitivity.csv").sort_values("zone")
    item = {"seeds": len(routes), "anchor_mean_n": routes.anchor_n.mean()}
    for d in (35, 105):
        values = routes[f"persistent_d{d}_n"]
        item[f"d{d}_mean_n"] = values.mean()
        item[f"d{d}_min_n"] = int(values.min())
        item[f"d{d}_max_n"] = int(values.max())
        item[f"v{d}"] = spatial[f"mean_d{d}_n"].tolist()
    result["paths"] = item
    stress = extra_trials(folder)
    zones = extra_trials(folder, zones=True)
    for key, case in stress.groupby("scenario"):
        region = zones.loc[zones.scenario == key].groupby("zone")
        spec = {"seeds": len(case), "anchor_mean_n": case.anchor_n.mean()}
        for d in (35, 105):
            values = case[f"persistent_d{d}_n"]
            spec[f"d{d}_mean_n"] = values.mean()
            spec[f"d{d}_min_n"] = int(values.min())
            spec[f"d{d}_max_n"] = int(values.max())
            spec[f"v{d}"] = region[f"same_d{d}_n"].mean().tolist()
        result[key] = spec
    trial = pd.read_csv(folder / "trials.csv")
    trial = pd.concat([trial, stress], ignore_index=True)
    for key, item in result.items():
        data = routes if key == "paths" else trial.loc[trial.scenario == key]
        record = data.loc[data.seed == 42026].iloc[0]
        item["surface"] = int(record.r41_surface_3mm_first_crest)
        item["beyond"] = int(record.past_r41_3mm_d3)
    return result


def inventory(folder, stations):
    """Build comparable daily zone, size and event ledgers directly from the two archives."""
    daily = pd.read_csv(folder / "daily.csv")
    with np.load(folder / "trajectories.npz") as f:
        t = dict(f)
    sizes, cls = np.unique(t["diameter_m"], return_inverse=True)
    state = t["states"]
    if (
        state.shape != (105, 5000)
        or len(sizes) != 5
        or not np.allclose(t["mass_kg"], 0.0002, rtol=0, atol=1e-14)
    ):
        raise ValueError("Expected the study cohort")
    position = stations[t["reach"]] + t["offset_m"]
    zone = np.minimum(19, np.floor(position * 20 / stations[-1]).astype(int))
    moved = t["distance_m"] > 0
    rest = np.isin(state, [3, 4]) & moved
    bins = (np.arange(len(state))[:, None] * 5 + cls) * 20 + zone
    group = np.eye(5, dtype=int)[cls]
    result = {"sizes": (sizes * 1000).round(6).tolist()}
    fields = {"rest_n": rest, "buried_n": t["cover_m"] > 0}
    for anchor in (1, 34):
        matched = rest & rest[anchor] & (zone == zone[anchor])
        matched[:anchor] = False
        unchanged = t["remobilizations"] == t["remobilizations"][anchor]
        fields["persistent_n" if anchor == 1 else "since35"] = matched & unchanged
        fields[f"reworked{anchor + 1}"] = matched & ~unchanged
    for name, mask in fields.items():
        a = np.bincount(bins[mask], minlength=105 * 5 * 20).reshape(105, 5, 20)
        if name in daily:
            np.testing.assert_array_equal(a.sum(axis=(1, 2)), daily[name].fillna(0))
        result[name] = np.concatenate((a.sum(axis=1, keepdims=True), a), axis=1).tolist()
    # New movement of a grain placed on a stationary inlet is its first pickup.
    previous = (state[:-1] == 3) & ~moved[:-1]
    resumed = np.diff(t["remobilizations"], axis=0, prepend=0)
    resumed[1:] -= (previous & moved[1:]).astype(int)
    for name, field in (
        ("exited_n", state == 5),
        ("moving_n", np.isin(state, [1, 2])),
        ("unreleased_n", state == 0),
        ("never_moved_n", (state == 3) & ~moved),
        ("remobilizations", resumed),
        ("burials", np.diff(t["burials"], axis=0, prepend=0)),
        ("exposures", np.diff(t["exposures"], axis=0, prepend=0)),
    ):
        totals = field @ group
        np.testing.assert_array_equal(totals.sum(axis=1), daily[name])
        result[name] = np.column_stack((totals.sum(axis=1), totals)).tolist()
    return result


def bundle(folder):
    bounds, base = relief()
    net = pd.read_csv(ROOT / "derived/network.csv")
    xy = np.vstack((net[["x0", "y0"]].to_numpy(), net[["x1", "y1"]].to_numpy()[-1]))
    line = shapely.LineString(xy)
    stations = np.r_[0.0, net.length_m.cumsum()]
    days = pd.read_csv(folder / "daily.csv", keep_default_na=False)
    route = np.column_stack((xy, stations))
    scenarios = multipliers(folder)
    counts = {
        name: inventory(path, stations)
        for name, path in (("anuga", folder), ("paths", folder / "paths"))
    }
    sizes = counts["anuga"]["sizes"]
    ranks = pd.read_csv(folder / "hydraulic_ranks.csv")
    if ranks.comparisons.nunique() != 1 or counts["paths"]["sizes"] != sizes:
        raise ValueError("Mismatched studies in comparison")
    rock = pd.read_csv(folder / "rock_screen.csv")
    critical = rock.groupby("diameter_mm").critical_pa.first().to_numpy()
    peak = rock[rock.diameter_mm == sizes[0]].sort_values("reach").peak_pa.to_numpy()
    survey = pd.read_csv(ROOT / "bed_evidence/channel_samples.csv")
    still = pd.read_csv(folder / "survivors.csv")
    causes = still.groupby(["routing", "day", "zone", "diameter_mm"], as_index=False).agg(
        n=("id", "count"), weak=("always_subcritical", "sum"), cover=("covered_when_above", "sum")
    )
    widths = pd.read_csv(folder / "flow/widths_zones.csv").sort_values(["q_m3_s", "zone"])
    np.testing.assert_array_equal(widths.zone, np.tile(np.arange(1, 21), 29))
    np.testing.assert_array_equal(widths.q_m3_s, np.repeat(np.unique(days.q_m3_s), 20))
    slots = pd.read_csv(folder / "conditional_slots.csv").sort_values(
        ["diameter_mm", "shear_fraction", "day"]
    )
    np.testing.assert_array_equal(slots.diameter_mm, np.repeat(sizes, 201 * 3))
    np.testing.assert_array_equal(slots.day, np.tile([35, 70, 105], 201 * 5))
    np.testing.assert_allclose(slots.shear_fraction, np.tile(np.repeat(np.arange(201) / 200, 3), 5))
    hold = slots.conditional_survival.to_numpy().reshape(5, 201, 3)
    cohorts = pd.read_csv(folder / "turnover.csv").query("start == 35 and end == 105")
    fields = cells(folder, line, stations)
    return {
        "survivors": rows(causes),
        "nearby": nearby(folder, bounds),
        "midpoints": np.column_stack(
            Transformer.from_crs(3157, 4326, always_xy=True).transform(
                *shapely.get_coordinates(
                    shapely.line_interpolate_point(
                        line, (np.arange(20) + 0.5) / 20, normalized=True
                    )
                ).T
            )
        )
        .round(6)
        .tolist(),
        "rankings": rows(ranks[["day", "zone", "cases_top_3"]]),
        "rankCases": int(ranks.comparisons.iloc[0]),
        "edges": rows(pd.read_csv(folder / "face_zones.csv")),
        "springs": (folder / "Springs.png").is_file(),
        "widths": rows(widths),
        "slots": hold.round(7).tolist(),
        "cohorts": rows(cohorts),
        "siteProfile": rows(pd.read_csv(folder / "site_profiles.csv")),
        "gauge": rows(pd.read_csv(folder / "gauge_zones.csv")),
        "influence": rows(pd.read_csv(folder / "site_influence.csv")),
        "bounds": bounds,
        "base": base,
        "line": route.round(3).tolist(),
        "length": stations[-1],
        "days": rows(days[["day", "block", "q_m3_s", "forcing_date", "flag"]]),
        "counts": counts,
        "sizes": sizes,
        "scenarios": scenarios,
        "fields": fields,
        "critical": critical.round(6).tolist(),
        "peak": peak.round(4).tolist(),
        "samples": rows(
            survey[
                [
                    "sample_id",
                    "station_m",
                    "x",
                    "y",
                    "site_type",
                    "cobble_pct",
                    "pebble_pct",
                    "sand_pct",
                    "silt_clay_pct",
                    "organics_pct",
                    "bedrock_exposed",
                ]
            ]
        ),
    }


def render(data, dest):
    page = Path(__file__).with_suffix(".html").read_text()
    script = Path(__file__).with_suffix(".js").read_text()
    body = json.dumps(data, separators=(",", ":"), ensure_ascii=False, allow_nan=False).replace(
        "<", "\\u003c"
    )
    dest.write_text(page.replace("/*VIEWER*/", script).replace("/*DATA*/", body))
    print(dest, dest.stat().st_size, "bytes")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--output", type=Path, default=OUT)
    root = p.parse_args().output
    data = bundle(root)
    if {v["q_m3_s"] for v in data["days"]} != set(data["fields"]["q"]) or "anuga" not in data[
        "scenarios"
    ]:
        raise ValueError(
            "Publish only after solving the complete 2-D response and sensitivity suite"
        )
    render(data, root / "Persistence.html")
