"""Audit the secondary 2-D path archive from disk, without invoking either solver."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import shapely as shp

if __package__:
    from .validate_cycles import DAYS, DEFAULT, REACHES, STUDY, ZONES, close, equal, require
else:
    from validate_cycles import DAYS, DEFAULT, REACHES, STUDY, ZONES, close, equal, require


def check_flow(folder, source, daily):
    path = folder.parent / "flow/cells.npz"
    equal(hashlib.sha256(path.read_bytes()).hexdigest(), source["cells_sha256"])
    equal(source["crs"], "EPSG:3157")
    with np.load(path) as f:
        m = dict(f)
    equal(len(m["q"]), 29)
    check_flux(folder, m, daily)
    return m


def check_flux(folder, m, daily):
    data = pd.read_csv(folder / "flux_projection.csv")
    equal(data.q_m3_s, m["q"])
    equal(m["q"], np.unique(daily.q_m3_s))
    require(np.isfinite(data.to_numpy()), "finite diagnostics")
    inside = (m["s"] >= 0) & (m["s"] < m["length"])
    equal(data.interior_wet_cells, m["active"][:, inside].sum(axis=1))
    require((data.connected > 0) & (data.connected <= data.interior_wet_cells), "connected cells")
    close(data.inflow_m3_s, m["q"])
    close(data.outflow_m3_s, m["q"])
    require(data.max_cell_residual_m3_s.between(0, 1e-8 * data.q_m3_s), "cell balance")
    require(data.reversed_fraction.between(0, 1), "reversed fraction")
    require(data[["face_relative_l2", "vector_relative_l2"]] >= 0, "projection corrections")


def check_geometry(t, m, net):
    xy, cell, state, dist = (t[k] for k in ("xy", "cell", "states", "distance_m"))
    live = state != 0
    equal(cell[~live], -1)
    require(np.isnan(xy[~live]), "absent positions")
    require(np.isfinite(xy[live]), "map coordinates")
    require((cell[live] >= 0) & (cell[live] < len(m["cells"])), "cell numbers")
    # Check signed distances to all three faces, including points stored at a face.
    v = m["xy"][m["cells"]]
    edges = np.roll(v, -1, axis=1) - v
    normals = edges[:, :, ::-1] * [-1, 1] / np.linalg.norm(edges, axis=2)[:, :, None]
    index = cell[live]
    s = m["s"][index]
    require((s >= 0) & (s < m["length"]), "no cells beyond cuts")
    delta = xy[live][:, None] - m["origin"] - v[index]
    inner = (normals[index] * delta).sum(axis=2)
    require(inner >= -1e-6, "point outside assigned triangle")
    # Every exit must be on a face shared with the downstream pad.
    a = m["cells"].astype("int64")
    b = np.roll(a, -1, axis=1)
    key = np.minimum(a, b) * len(m["xy"]) + np.maximum(a, b)
    outlet = np.isin(key, key[m["s"] >= m["length"]])
    at_exit = (outlet[index] & (abs(inner) < 1e-6)).any(axis=1)
    require(at_exit[state[live] == 5], "exit away from outlet")
    chord = np.linalg.norm(np.diff(xy, axis=0), axis=2)
    require(np.diff(dist, axis=0) >= 0, "negative travel")
    require((chord <= np.diff(dist, axis=0) + 1e-6) | ~live[:-1], "jump exceeds path length")
    close(np.diff(dist, axis=0)[state[:-1] == 5], 0)
    # A change in forcing may reverse a face. Zero-distance transfers cannot
    # register as new transport episodes or exchange a stationary grain's cell.
    still = np.diff(dist, axis=0) == 0
    equal(np.diff(t["remobilizations"], axis=0)[still], 0)
    equal(np.diff(cell, axis=0)[still & live[:-1]], 0)
    resting = np.isin(state[:-1], [3, 4])
    equal(np.diff(t["remobilizations"], axis=0)[resting] > 0, ~still[resting])
    # Use closest station for zone membership. Actual travel can include lateral motion.
    line = shp.LineString(np.vstack((net[["x0", "y0"]], net[["x1", "y1"]].iloc[-1])))
    close(line.length, m["length"])
    points, recover = np.unique(xy[live], axis=0, return_inverse=True)
    station = np.zeros_like(dist)
    station[live] = shp.line_locate_point(line, shp.points(points))[recover.ravel()]
    station[state == 5] = line.length
    equal(t["reach"], np.searchsorted(net.from_m, station, side="right") - 1)
    close(station, net.from_m.to_numpy()[t["reach"]] + t["offset_m"], 1e-6)
    return station


def linear_segment_stress(m, cell, q, start, end, critical):
    """Independently recover the available mobile segment with barycentric coordinates."""
    selected = m["cells"][cell]
    vertices = m["xy"][selected]
    # Rebuild vertex stresses directly from exported cell areas and connectivity.
    values = np.empty(selected.shape)
    for step in np.unique(q):
        wet = m["active"][step]
        nodes = m["cells"][wet].ravel()
        a = np.repeat(m["areas"][wet], 3)
        v = np.bincount(nodes, a * np.repeat(m["tau"][step, wet], 3))
        area = np.bincount(nodes, a)
        use = q == step
        idx = selected[use]
        values[use] = v[idx] / area[idx]
    system = np.concatenate((vertices, np.ones((*vertices.shape[:-1], 1))), axis=2)
    # Solve for the affine coordinates of the logged endpoints in each cell.
    pts = np.stack((start, end), axis=1) - m["origin"]
    rhs = np.concatenate((pts, np.ones((*pts.shape[:-1], 1))), axis=2)
    bary = rhs @ np.linalg.inv(system)
    a, b = bary[:, 0], bary[:, 1]
    weights = b - a
    reach = np.divide(-a, weights, out=np.full_like(a, np.inf), where=weights < 0).min(axis=1)
    initial = (values * a).sum(axis=1)
    change = (values * weights).sum(axis=1)
    require(initial > critical - 1e-7, "subcritical start")
    require(initial + change > critical - 1e-7, "segment crosses a mobility boundary")
    stop = np.divide(critical - initial, change, out=np.full_like(change, np.inf), where=change < 0)
    # The midpoint is between the start and the next face or threshold. A random
    # stop or time boundary may truncate the actual motion before that point.
    return initial + 0.5 * np.minimum(reach, stop) * change


def check_segments(folder, t, m, daily, *, linear=False):
    seg = pd.read_csv(folder / "segments.csv")
    ids = seg.id.to_numpy()
    dia = t["diameter_m"]
    sample = np.concatenate([np.flatnonzero(dia == d)[:4] for d in np.unique(dia)])
    equal(np.unique(ids), np.sort(sample[t["distance_m"][-1, sample] > 0]))
    close(seg.diameter_mm, dia[ids] * 1000)
    require(seg.state.isin([1, 2]), "motion states")
    require((seg.t0_s >= t["release_s"][ids] - 1e-7) & (seg.t1_s > seg.t0_s), "segment times")
    start, end = seg[["x0", "y0"]].to_numpy(), seg[["x1", "y1"]].to_numpy()
    length = np.linalg.norm(end - start, axis=1)
    for i, part in seg.groupby("id"):
        j = part.index.to_numpy()
        require(part.t0_s.to_numpy()[1:] >= part.t1_s.to_numpy()[:-1] - 1e-7, "time overlap")
        close(end[j[:-1]] - start[j[1:]], 0, 1e-7)
        close((part.t1_s - part.t0_s).sum(), t["motion_s"][i], 1e-5)
        completed = np.searchsorted(part.t1_s, t["times_s"] + 1e-7, side="right")
        close(np.r_[0, length[j].cumsum()][completed], t["distance_m"][:, i], 1e-5)
        live = t["states"][:, i] != 0
        pos = np.vstack([start[j[0]], end[j]])[completed]
        close(t["xy"][live, i] - pos[live], 0, 1e-7)
    # Locate every travel segment independently by its midpoint. Verify its cell is
    # wet and its speed agrees with the grain closure using the archived local stress.
    triangles = shp.polygons(m["xy"][m["cells"]])
    mid = shp.points((start + end) / 2 - m["origin"])
    row, cell = shp.STRtree(triangles).query(mid, predicate="within")
    equal(np.sort(row), np.arange(len(ids)))
    for point in (start, end):
        error = shp.distance(shp.points(point[row] - m["origin"]), triangles[cell])
        require(error < 1e-6, "segment crosses an unrecorded face")
    day = np.searchsorted(t["times_s"], seg.t1_s.to_numpy()[row] - 1e-8)
    q = np.searchsorted(m["q"], daily.q_m3_s.to_numpy()[day])
    require(m["active"][q, cell], "travel outside wet mesh")
    h, hu, hv, tau = (m[key][q, cell].astype(float) for key in ("h", "hu", "hv", "tau"))
    u = np.hypot(hu, hv) / h
    d = dia[ids[row]]
    g = 9.81
    ds = d * (18.32 * g / 1e-12) ** (1 / 3)
    critical = (0.3 / (1 + 1.2 * ds) + 0.055 * (1 - np.exp(-0.02 * ds))) * 18320 * g * d
    if linear:
        tau = linear_segment_stress(m, cell, q, start[row], end[row], critical)
    require(tau > critical, "travel at subcritical stress")
    settling = 0.8 * 18.32 * g * d**2 / (18e-6 + np.sqrt(0.75 * 18.32 * g * d**3))
    rouse = settling / (0.4 * np.sqrt(tau / 1000))
    equal(seg.state.to_numpy()[row], np.where(rouse <= 2.5, 1, 2))
    saltation = 1.5 * np.sqrt(18.32 * g * d) * (tau / critical - 1) ** 0.6
    speed = np.where(rouse <= 2.5, u / (1 + 0.1 * rouse), np.minimum(0.75 * u, saltation))
    # Inputs were archived in float32. Compare lengths rather than dividing by tiny times.
    np.testing.assert_allclose(
        length[row], speed * (seg.t1_s - seg.t0_s).to_numpy()[row], rtol=2e-6, atol=1e-7
    )
    return len(seg)


def check_ledger(t, daily):
    state, dist, mass = t["states"], t["distance_m"], t["mass_kg"]
    equal(state.shape, (len(daily), 5000))
    close(mass, 0.0002)
    equal(t["source"], 0)
    require((t["release_s"] >= 0) & (t["release_s"] < 2 * 86400), "release window")
    sizes, counts = np.unique(t["diameter_m"], return_counts=True)
    close(sizes * 1000, [0.05, 0.1, 0.5, 1, 3])
    equal(counts, 1000)
    require(np.isfinite(t["cover_m"]) & (t["cover_m"] >= 0), "cover")
    equal(t["times_s"], daily.day * 86400)
    equal(state == 0, t["times_s"][:, None] <= t["release_s"])
    equal(state == 5, np.maximum.accumulate(state == 5, axis=0))
    equal(t["rock"], False)
    equal(t["captures"], 0)
    equal(t["escapes"], 0)
    equal(t["burials"] - t["exposures"], t["cover_m"] > 0)
    equal(t["cover_m"] > 0, state == 4)
    equal(t["depositions"] - t["remobilizations"], np.isin(state, [3, 4]))
    placed = (state == 3) & (dist == 0)
    rest = np.isin(state, [3, 4]) & (dist > 0)
    masks = {
        "unreleased": state == 0,
        "never_moved": placed,
        "moving": np.isin(state, [1, 2]),
        "surface": (state == 3) & (dist > 0),
        "buried": state == 4,
        "rock": t["rock"],
        "exited": state == 5,
    }
    equal(sum(v.astype(int) for v in masks.values()), 1)
    for key, mask in masks.items():
        equal(daily[key + "_n"], mask.sum(axis=1))
        close(daily[key + "_kg"], mask @ mass)
    close(daily.mass_error_kg, 0, 1e-10)
    initial = np.diff(placed.astype(int), axis=0, prepend=0)
    equal(daily.initial_placements, (initial > 0).sum(axis=1))
    equal(daily.first_pickups, (initial < 0).sum(axis=1))
    for key in ("depositions", "remobilizations", "burials", "exposures", "entries"):
        events = np.diff(t[key], axis=0, prepend=0)
        if key == "depositions":
            events -= initial > 0
        if key == "remobilizations":
            events -= initial < 0
        require(events >= 0, key)
        equal(daily[key], events.sum(axis=1))
    equal(daily.rest_n, rest.sum(axis=1))
    equal((daily.depositions - daily.remobilizations).cumsum(), daily.rest_n)
    same = rest & (t["remobilizations"] == t["remobilizations"][1]) & (dist == dist[1])
    same[1:] = np.logical_and.accumulate(same[1:], axis=0)
    equal(same[1:].sum(axis=1), daily.persistent_n.iloc[1:])
    close(same[1:] @ mass, daily.persistent_kg.iloc[1:])
    return rest, same


def check_tables(folder, t, rest, same, net, station, *, block_days=35):
    zones = pd.read_csv(folder / "zones.csv")
    sizes = pd.read_csv(folder / "sizes.csv")
    equal(zones.zone, ZONES)
    edges = np.linspace(0, net.to_m.iloc[-1], 21)
    close(zones.from_m, edges[:-1])
    close(zones.to_m, edges[1:])
    zone = np.searchsorted(edges[1:-1], station, side="right")
    equal(zones.anchor_n, np.bincount(zone[1, rest[1]], minlength=20))
    equal(net.anchor_n, np.bincount(t["reach"][1, rest[1]], minlength=len(net)))
    for day in (3, 16, 20, 28, 29, 35, 70, 105):
        i = day - 1
        for key, mask in (("same", same[i]), ("rest", rest[i])):
            equal(zones[f"{key}_d{day}_n"], np.bincount(zone[i, mask], minlength=20))
            if day % block_days == 0:
                idx = t["reach"][i, mask]
                equal(net[f"{key}_b{day // block_days}_n"], np.bincount(idx, minlength=len(net)))
                close(
                    net[f"{key}_b{day // block_days}_kg"],
                    np.bincount(idx, t["mass_kg"][mask], minlength=len(net)),
                )
    equal(np.sort(sizes.day.unique()), [2, 3, 16, 20, 28, 29, 35, 70, 105])
    for d in np.unique(t["diameter_m"]):
        ids = t["diameter_m"] == d
        rows = sizes[sizes.diameter_mm == d * 1000]
        index = rows.day.to_numpy() - 1
        equal(len(np.unique(index)), 9)
        equal(rows.initial_n, ids.sum())
        equal(rows.anchor_n, rest[1, ids].sum())
        equal(rows.rest_n, rest[:, ids].sum(axis=1)[index])
        equal(rows.persistent_n, same[:, ids].sum(axis=1)[index])
        equal(rows.buried_n, (t["cover_m"][:, ids] > 0).sum(axis=1)[index])
        equal(rows.exited_n, (t["states"][:, ids] == 5).sum(axis=1)[index])
        close(rows.distance_mean_m, t["distance_m"][:, ids].mean(axis=1)[index])
    return zones


def check_trials(folder, source, daily, zones, t, rest):
    trials = pd.read_csv(folder / "trials.csv")
    panel = pd.read_csv(folder / "zone_trials.csv")
    scores = pd.read_csv(folder / "zone_sensitivity.csv")
    equal(trials.seed, np.arange(source["seeds"]) + 42026)
    equal(scores.zone, ZONES)
    equal(panel.zone, np.tile(ZONES, len(trials)))
    equal(panel.seed, np.repeat(trials.seed.to_numpy(), 20))
    close(panel.iloc[:20][zones.columns], zones)
    close(trials.mass_error_kg, 0, 1e-10)
    target = (t["diameter_m"] == 0.003) & (t["reach"][2] == 41) & (t["states"][2] == 3)
    equal(trials.r41_surface_3mm_first_crest.iloc[0], target.sum())
    equal(trials.past_r41_3mm_d3.iloc[0], ((t["diameter_m"] == 0.003) & (t["reach"][2] > 41)).sum())
    for day in (35, 105):
        unchanged = t["remobilizations"][day - 1] == t["remobilizations"][2]
        equal(
            trials[f"r41_surface_still_d{day}"].iloc[0], (target & rest[day - 1] & unchanged).sum()
        )
    equal(panel.groupby("seed").anchor_n.sum(), trials.anchor_n)
    close(scores.anchor_mean_n, panel.groupby("zone").anchor_n.mean())
    prev, prev_zone = trials.anchor_n, panel.anchor_n
    for day in (3, 35, 70, 105):

        def key(name, d=day):
            values = trials[f"{name}_d{d}_n"]
            equal(values.iloc[0], daily[name + "_n"].iloc[d - 1])
            require(values >= 0, name)
            return values

        equal(key("moving") + key("rest") + key("exited") + key("never_moved"), len(t["mass_kg"]))
        require(key("buried") <= key("rest"), "burial accounting")
        persisted = key("persistent")
        require(persisted <= prev, "persistent count increased")
        retained = panel[f"same_d{day}_n"]
        require(
            retained.between(0, prev_zone) & (retained <= panel[f"rest_d{day}_n"]), "zone retention"
        )
        equal(retained.groupby(panel.seed).sum(), persisted)
        equal(panel.groupby("seed")[f"rest_d{day}_n"].sum(), key("rest"))
        prev, prev_zone = persisted, retained
        if day in (35, 105):
            group = retained.groupby(panel.zone)
            mean = group.mean()
            close(scores[f"mean_d{day}_n"], mean)
            close(scores[f"rank_d{day}"], mean.rank(method="min", ascending=False).where(mean > 0))
            if day == 105:
                equal(scores.min_d105_n, group.min())
                equal(scores.max_d105_n, group.max())


def audit(output):
    folder = output / "paths"
    source = json.loads((folder / "source.json").read_text())
    daily = pd.read_csv(folder / "daily.csv")
    # Parse exact vertex coordinates. Even an ulp can change station ties at bends.
    geometry = ("x0", "x1", "y0", "y1", "from_m", "to_m")
    net = pd.read_csv(folder / "by_reach.csv", converters=dict.fromkeys(geometry, float))
    equal(net.reach, REACHES)
    equal(daily.day, DAYS)
    equal(daily.block, np.repeat([1, 2, 3], 35))
    record = pd.read_csv(STUDY / "derived/daily.csv")
    hydrograph = record[record.date.between("1939-04-27", "1939-05-31")]
    equal(daily.forcing_date, np.tile(hydrograph.date, 3))
    equal(daily.q_m3_s, np.tile(hydrograph.q_m3_s, 3))
    with np.load(folder / "trajectories.npz") as f:
        t = dict(f)
    m = check_flow(folder, source, daily)
    rest, same = check_ledger(t, daily)
    station = check_geometry(t, m, net)
    n = check_segments(folder, t, m, daily)
    zones = check_tables(folder, t, rest, same, net, station)
    check_trials(folder, source, daily, zones, t, rest)
    print(
        f"PASS: {len(t['mass_kg'])} paths, {n} sampled motion segments, {len(daily)} days, "
        f"{source['seeds']} seeds, {len(zones)} zones, {len(m['q'])} flows"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT)
    audit(parser.parse_args().output)
