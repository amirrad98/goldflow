"""Test how cell boundaries affect the 1939 reference survivors. No solver or rerouting."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import shapely as shp
import yaml

from goldflow.hydrology.streamlines import Triangles
from goldflow.particles import critical_shear

STUDY = Path(__file__).resolve().parents[1]
OUT = STUDY.parents[1] / "outputs/wingdam_cycles"
COMMON = np.array([7.99, 11.0, 21.3, 22.4, 49.3])
TOL_M = 1e-7


def closest_edge(mesh, cell, points):
    """Return perpendicular distances, the adjacent cell and any vertex ties."""
    normals = mesh.normal[cell]
    delta = points[:, None] - mesh.v[cell]
    depth = -(normals * delta).sum(axis=2) / np.linalg.norm(normals, axis=2)
    if not np.all(depth >= -TOL_M):
        raise ValueError("Resident outside its archived triangle")
    tied = (depth <= TOL_M).sum(axis=1) > 1
    neighbour = mesh.next[cell, depth.argmin(axis=1)]
    return np.abs(depth.min(axis=1)), np.where(tied, -1, neighbour), tied


def locate(grid, points):
    """Only use a new cell when exactly one triangle is within the distance tolerance."""
    triangles = shp.polygons(grid["xy"][grid["cells"]])
    i, j = shp.STRtree(triangles).query(
        shp.points(points - grid["origin"]), predicate="dwithin", distance=TOL_M
    )
    count = np.bincount(i, minlength=len(points))
    result = np.full(len(points), -1)
    result[i[count[i] == 1]] = j[count[i] == 1]
    return result, count


def sample(grid, q, cell):
    """Missing values represent unmatched locations or no connected wet observation."""
    i = np.searchsorted(grid["q"], q)
    if np.any(i >= len(grid["q"])) or not np.array_equal(grid["q"][i], q):
        raise ValueError("Missing a required discharge")
    good = (cell >= 0) & grid["active"][i[:, None], cell]
    tau = grid["tau"][i[:, None], cell].astype(float)
    if not np.isfinite(tau[good]).all():
        raise ValueError("Missing shear in a connected wet cell")
    return np.where(good, tau, np.nan)


def residents(folder, main):
    daily = pd.read_csv(folder / "daily.csv")
    reaches = pd.read_csv(folder / "by_reach.csv")
    base = yaml.safe_load((STUDY / "wingdam.yaml").read_text())
    mesh = Triangles(main["xy"], main["cells"], main["s"] < 0, main["s"] >= main["length"])
    with np.load(folder / "trajectories.npz") as t:
        # Independently require unbroken rest and positive previous motion.
        resting = np.isin(t["states"][1:], [3, 4]).all(axis=0)
        moved = t["distance_m"][1] > 0
        unchanged = (np.diff(t["remobilizations"][1:], axis=0) == 0).all(axis=0)
        ids = np.flatnonzero(resting & moved & unchanged)
        if len(daily) != 105 or len(ids) != daily.persistent_n.iloc[-1]:
            raise ValueError("Daily persistence and archived resident IDs differ")
        for name in ("distance_m", "xy", "cell"):
            data = t[name][1:, ids]
            np.testing.assert_array_equal(data, np.broadcast_to(data[0], data.shape))
        points = t["xy"][1, ids]
        cell = t["cell"][1, ids]
        exposed = t["cover_m"][2:, ids] == 0
        grain = t["diameter_m"][ids]
    line = shp.LineString(np.vstack((reaches[["x0", "y0"]], reaches[["x1", "y1"]].iloc[-1])))
    station = shp.line_locate_point(line, shp.points(points))
    zone = np.minimum(20, 1 + (20 * station / line.length).astype(int))
    np.testing.assert_array_equal(
        np.bincount(zone, minlength=21)[1:], pd.read_csv(folder / "zones.csv").same_d105_n
    )
    gap, neighbour, tied = closest_edge(mesh, cell, points - main["origin"])
    edge = gap <= TOL_M
    q = daily.q_m3_s.to_numpy()[2:]
    tau = sample(main, q, cell)
    if not np.isfinite(tau).any(axis=0).all():
        raise ValueError("No wet support for a resident")
    peak = np.nanmax(tau, axis=0)
    critical = critical_shear(grain, base["particles"]["density_kg_m3"])
    avg = (tau + sample(main, q, np.where(edge, neighbour, -1))) / 2
    above = avg > critical
    recorded = daily.block.to_numpy()[2:] == 1
    return pd.DataFrame(
        {
            "id": ids,
            "zone": zone,
            "station_m": station,
            "x_m": points[:, 0],
            "y_m": points[:, 1],
            "diameter_mm": grain * 1000,
            "cell": cell,
            "cell_area_m2": main["areas"][cell],
            "edge_distance_m": gap,
            "nearest_neighbour": neighbour,
            "on_face": edge,
            "vertex_tie": tied,
            "critical_pa": critical,
            "wet_days": np.isfinite(tau).sum(axis=0),
            "peak_pa": peak,
            "always_subcritical": peak <= critical,
            "both_wet_days": np.isfinite(avg).sum(axis=0),
            "face_mean_peak_pa": pd.DataFrame(avg).max().to_numpy(),
            "first_day_mean_above": np.where(above.any(axis=0), above.argmax(axis=0) + 3, np.nan),
            "days_mean_above": above.sum(axis=0),
            "days_mean_above_exposed": (above & exposed).sum(axis=0),
            "days_mean_above_d3_35": above[recorded].sum(axis=0),
            "days_mean_above_exposed_d3_35": (above & exposed)[recorded].sum(axis=0),
        }
    )


def compare(name, main, grid, data, discharges=COMMON):
    """At fixed coordinates, compare the same observed discharges in every run."""
    rows = data[["id", "zone", "critical_pa", "always_subcritical"]].copy()
    rows.insert(0, "case", name)
    if name in ("main", "cut"):
        for k in ("origin", "cells", "xy"):
            np.testing.assert_array_equal(main[k], grid[k])
        cell = data.cell.to_numpy()
        rows["assignment"] = "original"
    else:
        cell, count = locate(grid, data[["x_m", "y_m"]].to_numpy())
        rows["assignment"] = np.select([count == 0, count > 1], ["outside", "tie"], "unique")
    rows["cell"] = cell
    tau = sample(grid, discharges, cell)
    rows["wet_flows"] = np.isfinite(tau).sum(axis=0)
    rows["above_flows"] = (tau > rows.critical_pa.to_numpy()).sum(axis=0)
    for q, stress in zip(discharges, tau, strict=True):
        rows[f"tau_Q{round(q * 100):04d}_pa"] = stress
    return rows


def load_grid(path):
    """Apply the same end cuts as the tracker before sampling exposure."""
    with np.load(path) as archive:
        data = {
            key: archive[key]
            for key in ("xy", "s", "length", "cells", "origin", "areas", "q", "active", "tau")
        }
    mesh = Triangles(data["xy"], data["cells"], data["s"] < 0, data["s"] >= data["length"])
    data["active"] = np.stack([mesh.route_mask(wet) for wet in data["active"]])
    return data


def audit(folder):
    flow = folder / "flow"
    main = load_grid(flow / "cells.npz")
    discharges = main["q"]
    np.testing.assert_array_equal(discharges, np.unique(pd.read_csv(folder / "daily.csv").q_m3_s))
    data = residents(folder / "paths", main)
    rows = [compare("main", main, main, data, discharges)]
    for name in ("coarse", "cut", "fine"):
        path = flow / f"{name}_cells.npz"
        grid = load_grid(path)
        rows.append(compare(name, main, grid, data, discharges))
    grids = pd.concat(rows, ignore_index=True)
    by_zone = data.groupby("zone").agg(
        stayed=("id", "size"),
        cells=("cell", "nunique"),
        on_face=("on_face", "sum"),
        always_subcritical=("always_subcritical", "sum"),
        mean_above=("days_mean_above", np.count_nonzero),
        mean_above_exposed=("days_mean_above_exposed", np.count_nonzero),
    )
    by_zone["max_per_cell"] = data.groupby(["zone", "cell"]).size().groupby(level=0).max()
    weak = grids.loc[grids.always_subcritical]
    summary = (
        weak.assign(
            unresolved=weak.cell < 0,
            all_wet=weak.wet_flows == len(discharges),
            exceeded=weak.above_flows > 0,
            wet_at_peak=weak.tau_Q4930_pa.notna(),
            exceeded_at_peak=weak.tau_Q4930_pa > weak.critical_pa,
        )
        .groupby("case")
        .agg(
            residents=("id", "size"),
            unresolved=("unresolved", "sum"),
            all_wet=("all_wet", "sum"),
            exceeded=("exceeded", "sum"),
            wet_at_peak=("wet_at_peak", "sum"),
            exceeded_at_peak=("exceeded_at_peak", "sum"),
        )
    )
    data.to_csv(folder / "face_residents.csv", index=False)
    by_zone.to_csv(folder / "face_zones.csv")
    grids.to_csv(folder / "face_grids.csv", index=False)
    summary.to_csv(folder / "face_subcritical.csv")
    print(by_zone.to_string())
    print(summary.to_string())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUT)
    audit(parser.parse_args().output)
