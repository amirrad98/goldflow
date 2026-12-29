"""Compare the two side-wall checks with the archived 1939 crest, without updating it."""

import argparse
import json
from importlib.metadata import version
from itertools import pairwise
from pathlib import Path

import numpy as np
import pandas as pd
import shapely
from trial import (
    ELAPSED,
    EXPORT,
    FLOW,
    HERE,
    LAST,
    SOURCES,
    STUDY,
    TEMP,
    Corridor,
    Q,
    baseline,
    digest,
    dry_start,
    extension,
    exterior,
    load_experiment,
    normal_depth,
)

from goldflow.cycles import window_stress
from goldflow.mesh_cycles import read_cells
from goldflow.particles import critical_shear

FIELDS = ("depth_m", "velocity_m_s", "shear_pa", "scour_shear_pa", "area_shear_pa")
CONTACT = [43906, 44776, 44778, 44857]


def thresholds(exp):
    grains = exp.base.particles
    return {
        f"{size:g}mm": float(
            critical_shear(size / 1000, grains.density_kg_m3, nu=grains.kinematic_viscosity_m2_s)
        )
        for size in grains.diameters_mm
    }


def wall_vertices(mesh):
    ring = exterior(mesh["cells"])
    return ring[: np.flatnonzero(ring == LAST).item() + 1]


def verify_control(mesh, state, active, tau, table):
    """Compare double precision primary fields to both published CSV and cell archive."""
    ref = load_experiment(HERE.parent / "replay.yaml")
    cells = read_cells(ref, EXPORT / "cells.npz")
    i = np.flatnonzero(cells["q"] == Q).item()
    with np.load(EXPORT / "cells.npz") as data:
        for key in mesh:
            np.testing.assert_array_equal(data[key], mesh[key])
    for key, array in {**state, "active": active, "tau": tau}.items():
        if key in ("active", "h", "hu", "hv", "tau"):
            np.testing.assert_array_equal(cells[key][i], array.astype(cells[key].dtype))
    published = pd.read_csv(EXPORT / "fields.csv")
    values = published.loc[published.discharge_m3_s == Q, table.columns]
    np.testing.assert_allclose(values, table, atol=1e-12, rtol=6e-12)


def read_case(case, exp, mesh, n):
    data = TEMP / case
    if case == "control" and (FLOW / "Q4930.npz").exists():
        data = FLOW / "Q4930"
    with np.load(data.with_suffix(".npz")) as src:
        state = dict(src)
    log = pd.read_csv(data.with_suffix(".csv")).drop(columns="wall_s")
    water = Corridor(mesh)
    if (
        state["mesh"] != water.digest
        or state["q"] != Q
        or state["alg"] != "DE1"
        or state["cut"] != 0
    ):
        raise ValueError(f"Check forcing and mesh in {case}")
    h, a = state["h"], state["areas"]
    if h.min() < -1e-7 or (a <= 0).any() or not np.isfinite(log.iloc[1:]).all().all():
        raise ValueError(f"Invalid water diagnostics in {case}")
    np.testing.assert_allclose(state["z"], mesh["z"], rtol=0, atol=1e-10)
    tri = mesh["xy"][mesh["cells"]]
    np.testing.assert_allclose(np.linalg.det(tri[:, 1:] - tri[:, :1]) / 2, a, rtol=0, atol=1e-9)
    np.testing.assert_array_equal(log.t_s, np.arange(0, ELAPSED + 1, 120))
    np.testing.assert_array_equal(log.q_m3_s, Q)
    np.testing.assert_allclose(log.source_m3, Q * log.t_s, atol=1e-9, rtol=1e-10)
    np.testing.assert_allclose(log.outflow_m3_s[1:], -log.boundary_m3.diff()[1:] / 120, rtol=1e-10)
    v0 = log.volume_m3.iloc[0]
    residual = log.volume_m3 - v0 - log.source_m3 - log.boundary_m3
    np.testing.assert_allclose(log.error_m3, residual, rtol=0, atol=1e-9)
    np.testing.assert_allclose(a @ h, log.volume_m3.iloc[-1], atol=1e-8, rtol=0)
    start = dry_start(mesh, n, exp) if case == "dry" else mesh
    initial = np.maximum(
        0, start["zref"] + normal_depth(exp.network, Q).depth_m[start["r"]] - start["z"]
    )
    np.testing.assert_allclose(a @ initial, v0, atol=1e-8, rtol=0)
    outlet_error = (log.outflow_m3_s.tail(3) / Q - 1).abs().max()
    last_l1 = log.l1_volume_fraction.tail(3).max()
    if not (outlet_error < 0.005 and last_l1 < 0.01 and residual.abs().max() < 1e-7 * Q * ELAPSED):
        raise ValueError(f"Check convergence and conservation for {case}")
    table, stats, active, tau = water.reduce(exp.network, state)
    if case == "control":
        verify_control(mesh, state, active, tau, table)
        np.testing.assert_array_equal(water.wall[active[water.wall]], CONTACT)
    table["scour_shear_pa"] = window_stress(
        exp.network, table.shear_pa.to_numpy()[None, :], exp.config.scour_span_m
    )[0]
    arc = shapely.LineString(mesh["xy"][wall_vertices(mesh)])
    min_dist = shapely.distance(shapely.polygons(tri[active]), arc).min()
    inside = active & water.inside
    patch = np.arange(len(a)) >= n
    patch_wall = water.wall[patch[water.wall]]
    added = active & patch
    summary = {
        "case": case,
        "q_m3_s": Q,
        "t_s": ELAPSED,
        "cells": len(a),
        "mesh_area_m2": a.sum(),
        "patch_cells": patch.sum(),
        "patch_area_m2": a[patch].sum(),
        "patch_ground_return_area_m2": a[patch] @ mesh["ground_area_fraction"][patch],
        "patch_any_return_area_m2": a[patch] @ mesh["any_area_fraction"][patch],
        "patch_initial_m3": a[patch] @ initial[patch],
        "patch_final_m3": a[patch] @ h[patch],
        "patch_connected_cells": added.sum(),
        "patch_connected_area_m2": a[added].sum(),
        "patch_connected_m3": a[added] @ h[added],
        "patch_connected_ground_return_area_m2": a[added] @ mesh["ground_area_fraction"][added],
        "patch_wall_cells": len(patch_wall),
        "patch_wall_min_z_m": mesh["z"][patch_wall].min() if len(patch_wall) else np.nan,
        "patch_wall_max_h_m": h[patch_wall].max() if len(patch_wall) else np.nan,
        "min_connected_distance_to_tested_wall_m": min_dist,
        "wall_contacts": stats["connected_wall_cells"],
        "wall_contact_max_h_m": stats["wall_depth_max_m"],
        "connected_interior_cells": inside.sum(),
        "connected_interior_area_m2": a[inside].sum(),
        "connected_interior_m3": a[inside] @ h[inside],
        "outlet_stage_m": log.outlet_stage_m.iloc[-1],
        "initial_m3": v0,
        "source_m3": log.source_m3.iloc[-1],
        "boundary_m3": log.boundary_m3.iloc[-1],
        "final_m3": a @ h,
        "peak_abs_residual_m3": log.error_m3.abs().max(),
        "outlet_m3_s": log.outflow_m3_s.iloc[-1],
        "last3_max_outlet_error_pct": 100 * outlet_error,
        "last3_max_l1_fraction": last_l1,
        "critical_3mm_pa": stats["critical_3mm_pa"],
    }
    return summary, log.assign(case=case), table, {**state, "active": active, "tau": tau}


def comparison(exp, meshes, fields, states, case, threshold):
    """Compare the same projected stations on reaches and the same physical cells on the mesh."""
    edges = exp.stations
    zones = np.linspace(0, edges[-1], 21)
    reach = {
        "case": case,
        "reach": np.arange(len(edges) - 1),
        "from_m": edges[:-1],
        "to_m": edges[1:],
    }
    for name in FIELDS:
        a, b = (fields[k][name].to_numpy() for k in ("control", case))
        reach["control_" + name] = a
        reach["test_" + name] = b
        reach["change_" + name] = b - a
    summaries = []
    cells = []
    old, new = states["control"], states[case]
    s = meshes["control"]["s"]
    s_new = meshes[case]["s"]
    n = len(s)
    for i, (lo, hi) in enumerate([(0, edges[-1]), *pairwise(zones)]):
        zone = "all" if i == 0 else f"{i:02}"
        overlap = np.maximum(0, np.minimum(edges[1:], hi) - np.maximum(edges[:-1], lo))
        np.testing.assert_allclose(overlap.sum(), hi - lo)
        label = {"case": case, "zone": zone, "from_m": lo, "to_m": hi}
        for name in FIELDS:
            delta = reach["change_" + name]
            ref = np.average(reach["control_" + name], weights=overlap)
            change = np.average(delta, weights=overlap)
            summaries.append(
                {
                    **label,
                    "metric": name,
                    "control_mean": ref,
                    "test_mean": ref + change,
                    "mean_change": change,
                    "percent_change": 100 * change / ref,
                    "mean_abs_change": np.average(abs(delta), weights=overlap),
                    "max_abs_change": np.max(abs(delta[overlap > 0])),
                }
            )
        before = old["active"] & (s >= lo) & (s < hi)
        after = new["active"] & (s_new >= lo) & (s_new < hi)
        common = before & after[:n]
        w = old["areas"][common]
        shear_diff = np.abs(new["tau"][:n][common] - old["tau"][common])
        depth_diff = np.abs(new["h"][:n][common] - old["h"][common])
        flips = (new["tau"][:n][common] > threshold) != (old["tau"][common] > threshold)
        cells.append(
            {
                **label,
                "control_area_m2": old["areas"][before].sum(),
                "test_area_m2": new["areas"][after].sum(),
                "shared_cells": common.sum(),
                "shared_area_m2": w.sum(),
                "lost_area_m2": old["areas"][before & ~common].sum(),
                "gained_old_area_m2": old["areas"][after[:n] & ~common].sum(),
                "gained_patch_area_m2": new["areas"][n:][after[n:]].sum(),
                "mean_abs_depth_change_m": np.average(depth_diff, weights=w),
                "max_abs_depth_change_m": depth_diff.max(),
                "mean_abs_tau_change_pa": np.average(shear_diff, weights=w),
                "max_abs_tau_change_pa": shear_diff.max(),
                "threshold_changes_3mm": flips.sum(),
                "threshold_change_area_3mm_m2": w[flips].sum(),
            }
        )
    # Preserve the actual locations behind area totals and the largest common-cell change.
    before = old["active"] & (s >= 0) & (s < edges[-1])
    after = new["active"][:n] & (s >= 0) & (s < edges[-1])
    common = before & after
    limits = thresholds(exp)
    np.testing.assert_allclose(limits["3mm"], threshold)
    crossed = {
        size: common & ((old["tau"] > limit) != (new["tau"][:n] > limit))
        for size, limit in limits.items()
    }
    largest = np.argmax(np.abs(old["tau"] - new["tau"][:n]) * common)
    changed = (before ^ after) | np.logical_or.reduce(list(crossed.values()))
    ids = np.union1d(np.flatnonzero(changed), [largest])
    mesh = meshes["control"]
    xy = mesh["origin"] + mesh["xy"][mesh["cells"][ids]].mean(axis=1)
    events = pd.DataFrame(
        {
            "case": case,
            "cell": ids,
            "zone": np.searchsorted(zones, s[ids], side="right"),
            "station_m": s[ids],
            "e_m": xy[:, 0],
            "n_m": xy[:, 1],
            "area_m2": old["areas"][ids],
            "control_connected": before[ids],
            "test_connected": after[ids],
            "control_h_m": old["h"][ids],
            "test_h_m": new["h"][ids],
            "control_tau_pa": old["tau"][ids],
            "test_tau_pa": new["tau"][ids],
            **{f"threshold_crossing_{size}": hit[ids] for size, hit in crossed.items()},
            "largest_abs_change": ids == largest,
        }
    )
    return pd.DataFrame(reach), pd.DataFrame(summaries), pd.DataFrame(cells), events


def seam(base, wider, states):
    """Original outer edge and new neighbour in EPSG:3157, including all dry edges."""
    vertices = wall_vertices(base)
    ids = set(vertices)
    records = {}
    for k, triangle in enumerate(wider["cells"]):
        if ids.intersection(triangle):
            for i, j in pairwise([*triangle, triangle[0]]):
                if i in ids and j in ids:
                    records[i, j] = k
    rows = []
    for i, j in pairwise(vertices):
        original, added = records[i, j], records[j, i]
        if original >= len(base["cells"]) or added < len(base["cells"]):
            raise ValueError("Expected one old and one added neighbour")
        a, b = base["xy"][[i, j]] + base["origin"]
        row = {
            "old_cell": original,
            "new_cell": added,
            "station_m": base["s"][original],
            "e0_m": a[0],
            "n0_m": a[1],
            "e1_m": b[0],
            "n1_m": b[1],
            "length_m": np.linalg.norm(b - a),
            "old_z_m": base["z"][original],
            "new_z_m": wider["z"][added],
            "old_ground_fraction": base["ground_area_fraction"][original],
            "new_ground_fraction": wider["ground_area_fraction"][added],
        }
        for case, state in states.items():
            row[case + "_old_h_m"] = state["h"][original]
            row[case + "_old_connected"] = state["active"][original]
            if case != "control":
                row[case + "_new_h_m"] = state["h"][added]
                row[case + "_new_connected"] = state["active"][added]
        rows.append(row)
    table = pd.DataFrame(rows)
    np.testing.assert_array_equal(
        np.sort(table[table.control_old_connected].old_cell.unique()), CONTACT
    )
    # Find the exact depth at which a feed-connected path is first lost.
    # A cell need not itself be shallow to depend on a shallower neighbour.
    h = states["control"]["h"]
    corridor = Corridor(base)
    potential = np.unique(h[(h > 0.02) & (h <= 0.03)])
    table["control_limiting_cell"] = pd.array([None] * len(table), dtype="Int64")
    table["control_limiting_h_m"] = np.nan
    for target in CONTACT:
        lo, hi = 0, len(potential)
        if corridor.connected(h > 0.03)[target]:
            raise ValueError("Expected all four original contacts to disconnect at 3 cm")
        while lo < hi:
            mid = (lo + hi) // 2
            if corridor.connected(h > potential[mid])[target]:
                lo = mid + 1
            else:
                hi = mid
        threshold = potential[lo]
        if (
            not corridor.connected(h >= threshold)[target]
            or corridor.connected(h > threshold)[target]
        ):
            raise ValueError("Failed to bracket the shallow link")
        table.loc[table.old_cell == target, "control_limiting_cell"] = np.flatnonzero(
            h == threshold
        ).item()
        table.loc[table.old_cell == target, "control_limiting_h_m"] = threshold
    return table


def sensitivity(meshes, states, n):
    """Vary only the depth cutoff used in the shared-edge connectivity test."""
    rows = []
    for case, mesh in meshes.items():
        water = Corridor(mesh)
        state = states[case]
        for limit in (0.01, 0.02, 0.025, 0.03, 0.05, 0.1):
            # Corridor.connected thresholds at 0.02. Supply a Boolean 0/1 mask.
            deep = state["h"] > limit
            connected = water.connected(deep)
            if limit == 0.02:
                np.testing.assert_array_equal(connected, state["active"])
            rows.append(
                {
                    "case": case,
                    "cutoff_m": limit,
                    "lateral_cells_deeper": deep[water.wall].sum(),
                    "connected_lateral_cells": connected[water.wall].sum(),
                    "original_four_connected": connected[CONTACT].sum(),
                    "connected_patch_cells": connected[n:].sum(),
                    "connected_patch_m3": (state["h"][n:] * state["areas"][n:])[
                        connected[n:]
                    ].sum(),
                }
            )
    return pd.DataFrame(rows)


def run(output):
    exp, base = baseline()
    wide = extension(base)
    meshes = {"control": base, "wide": wide, "dry": wide}
    logs, summaries, fields, states = [], [], {}, {}
    n = len(base["cells"])
    for case, mesh in meshes.items():
        result, log, fields[case], states[case] = read_case(case, exp, mesh, n)
        summaries.append(result)
        logs.append(log)
    summary = pd.DataFrame(summaries)
    np.testing.assert_array_equal(summary.outlet_stage_m, summary.outlet_stage_m.iloc[0])
    checks = [
        comparison(exp, meshes, fields, states, case, summary.critical_3mm_pa.iloc[0])
        for case in meshes
        if case != "control"
    ]
    tables = {"runs": summary, "balance": pd.concat(logs), "seam": seam(base, wide, states)}
    tables["cutoffs"] = sensitivity(meshes, states, n)
    for case in meshes:
        np.testing.assert_array_equal(states[case]["areas"][:n], states["control"]["areas"])
    np.testing.assert_allclose(wide["tile_area_fraction"][n:], 1, rtol=0, atol=1e-10)
    for name, parts in zip(
        ("reaches", "zones", "cell_overlap", "changed_cells"),
        zip(*checks, strict=True),
        strict=True,
    ):
        tables[name] = pd.concat(parts, ignore_index=True)
    output.mkdir(exist_ok=True, parents=True)
    for name, table in tables.items():
        precision = None if name in {"balance", "runs"} else "%.12g"
        table.to_csv(output / (name + ".csv"), index=False, float_format=precision)
    manifest = {
        "inputs": {f"derived/{k}": digest(STUDY / "derived" / k) for k in SOURCES},
        "published_fields_sha256": digest(EXPORT / "fields.csv"),
        "mesh_sha256": {k: Corridor(m).digest for k, m in meshes.items()},
        "runtime": {
            lib: version(lib)
            for lib in ["anuga", "meshpy", "numpy", "pandas", "shapely", "rasterio"]
        },
        "extension_threads": 1,
        "solver": "ANUGA DE1",
        "station": exp.config.station,
        "date": "1939-05-16",
        "daily_discharge_m3_s": Q,
        "study_crs": exp.crs,
        "scour_span_m": exp.config.scour_span_m,
        "nominal_critical_shear_pa": thresholds(exp),
        "density_kg_m3": exp.base.particles.density_kg_m3,
        "nu_m2_s": exp.base.particles.kinematic_viscosity_m2_s,
    }
    (output / "inputs.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(summary.to_string(index=False))
    print(tables["zones"].query("zone in ['08','13','18','all']").to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE)
    args = parser.parse_args()
    run(args.output)
