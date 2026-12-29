"""Bundle recorded direct 2-D parcel coordinates and motion segments for offline inspection."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from brief import encode, relief, rows
from persistence import OUT, ROOT, packed

from goldflow.particles import critical_shear


def water(root):
    with np.load(root / "flow/cells.npz") as mesh:
        active = mesh["active"]
        keep = active.any(axis=0) & (mesh["s"] >= 0) & (mesh["s"] < mesh["length"])
        nodes, tri = np.unique(mesh["cells"][keep].ravel(), return_inverse=True)
        wet = active[:, keep]
        threshold = float(critical_shear(0.003, 19320))
        above = mesh["tau"][:, keep] > threshold
        return {
            "origin": mesh["origin"].tolist(),
            "q": mesh["q"].tolist(),
            "n": int(keep.sum()),
            "vertices": packed(mesh["xy"][nodes] * 20, "<u2"),
            "faces": packed(tri, "<u2"),
            "h": packed(np.where(wet, mesh["h"][:, keep] * 1000, 0), "<u2"),
            "tau": packed(np.where(wet, mesh["tau"][:, keep] * 10, 0), "<u2"),
            "threshold": threshold,
            "above": encode(np.packbits(above, bitorder="little").tobytes()),
        }


def snapshots(folder, days, origin):
    with np.load(folder / "trajectories.npz") as t:
        state = t["states"]
        distance = t["distance_m"]
        moved = distance > 0
        rest = np.isin(state, [3, 4]) & moved
        restarts = t["remobilizations"]
        reach = t["reach"]
        stayed = rest & rest[1] & (restarts == restarts[1]) & (reach == reach[1])
        stayed[0] = False
        if not (
            np.array_equal(rest.sum(1), days.rest_n)
            and np.array_equal(stayed.sum(1)[1:], days.persistent_n.iloc[1:])
            and np.array_equal((state == 5).sum(1), days.exited_n)
        ):
            raise ValueError("Trajectory inventory does not match daily ledger")
        # Codes 6 and 7 identify continuously resting and never-mobile parcels.
        codes = np.where(stayed, 6, np.where(np.isin(state, [3, 4]) & ~moved, 7, state))
        on_map = rest | np.isin(state, [1, 2])
        local = t["xy"][on_map] - origin
        cover = t["cover_m"][on_map] * 1000
        if not np.isfinite(local).all():
            raise ValueError("Missing daily coordinates for in-domain parcel")
        mm = (t["diameter_m"] * 1000).round(6)
        sizes, index = np.unique(mm, return_inverse=True)
        net = pd.read_csv(ROOT / "derived/network.csv")
        station = net.station_start_m.to_numpy()[reach[on_map]] + t["offset_m"][on_map]
        band = np.minimum(19, np.floor(station / net.station_end_m.iloc[-1] * 20))
        return {
            "n": len(mm),
            "sizes": sizes.tolist(),
            "size": encode(index.astype("u1").tobytes()),
            "states": encode(codes.astype("u1").tobytes()),
            "band": encode(band.astype("u1").tobytes()),
            "xy": packed(local * 20, "<u2"),
            "distance": packed(distance[on_map] * 10, "<u4"),
            # Reserve one code for positive sub-millimetre cover.
            "cover": packed(np.where((cover > 0) & (cover < 1), 65535, cover), "<u2"),
        }, mm


def comparison(root, sizes, main):
    with (
        np.load(root / "trajectories.npz") as primary,
        np.load(root / "paths/trajectories.npz") as direct,
    ):
        for key in ("diameter_m", "mass_kg", "release_s", "times_s"):
            if not np.array_equal(primary[key], direct[key]):
                raise ValueError(f"Primary and direct runs differ in {key}")
        mm = np.round(primary["diameter_m"] * 1000, 6)
        if not np.allclose(primary["mass_kg"], 0.0002, atol=1e-12, rtol=0):
            raise ValueError("Expected equal normalized parcel masses")
        reach, state = primary["reach"], primary["states"]
        rest = (primary["distance_m"] > 0) & np.isin(state, [3, 4])
        n = primary["remobilizations"]
        same = rest & rest[1] & (n == n[1]) & (reach == reach[1])
        if not (
            np.array_equal(rest.sum(1), main.rest_n)
            and np.array_equal(same.sum(1)[1:], main.persistent_n.iloc[1:])
        ):
            raise ValueError("Primary trajectory inventory does not match daily ledger")
        by_size = np.stack(
            [
                np.column_stack([a[:, mask].sum(1) for a in (rest, same, state == 5)])
                for mask in [mm > 0, *[mm == d for d in sizes]]
            ]
        )
        local = []
        for t in (primary, direct):
            coarse = mm == 3
            here = (t["reach"] == 41) & coarse & (t["states"] == 3)
            past = (t["reach"] > 41) & coarse
            local.append(np.column_stack((here.sum(1), past.sum(1))).tolist())
        return {"primary": by_size.tolist(), "r41": local}


def examples(folder, mm, origin):
    df = pd.read_csv(folder / "segments.csv", converters={"t0_s": float, "t1_s": float})
    df = df.sort_values(["id", "t0_s"])
    if df.empty or not (df.t1_s > df.t0_s).all():
        raise ValueError("Expected positive-duration motion segments")
    journeys = []
    for pid, group in df.groupby("id"):
        pid = int(pid)
        if not (0 <= pid < len(mm)) or not np.allclose(mm[pid], group.diameter_mm):
            raise ValueError("Segment IDs or size classes disagree")
        time = group[["t0_s", "t1_s"]].to_numpy(float)
        points = group[["x0", "y0", "x1", "y1"]].to_numpy().reshape(-1, 2, 2) - origin
        dist = np.linalg.norm(points[:, 1] - points[:, 0], axis=1).sum()
        if np.any(time[1:, 0] < time[:-1, 1] - 1e-5) or not np.isfinite(points).all():
            raise ValueError("Invalid recorded motion")
        journeys.append(
            {
                "id": pid,
                "mm": mm[pid],
                "distance": round(float(dist), 2),
                "motion_days": int(np.unique(np.floor(time[:, 0] / 86400)).size),
                "time": encode(time.astype("<f8").tobytes()),
                "xy": encode(points.astype("<f4").tobytes()),
                "state": encode(group.state.to_numpy("u1").tobytes()),
            }
        )
    return sorted(journeys, key=lambda j: (j["mm"], -j["distance"]))


def bundle(root):
    folder = root / "paths"
    days = pd.read_csv(folder / "daily.csv")
    main = pd.read_csv(root / "daily.csv")
    if not days[["day", "q_m3_s", "forcing_date"]].equals(main[["day", "q_m3_s", "forcing_date"]]):
        raise ValueError("Response calendars differ")
    fields = water(root)
    if set(days.q_m3_s) - set(fields["q"]):
        raise ValueError("Missing solved discharges")
    points, mm = snapshots(folder, days, fields["origin"])
    paths = examples(folder, mm, fields["origin"])
    net = pd.read_csv(ROOT / "derived/network.csv")
    xy = np.vstack([net[["x0", "y0"]].to_numpy(), net[["x1", "y1"]].iloc[-1].to_numpy()])
    line = np.column_stack((xy - fields["origin"], np.r_[0.0, net.station_end_m]))
    bounds, image = relief()
    return {
        "line": line.round(3).tolist(),
        "bounds": bounds,
        "relief": image,
        "days": rows(days[["day", "q_m3_s", "forcing_date", "flag", "block"]]),
        "compare": comparison(root, points["sizes"], main),
        "fields": fields,
        "points": points,
        "examples": paths,
    }


def render(data, dest):
    text = Path(__file__).with_suffix(".html").read_text()
    js = Path(__file__).with_suffix(".js").read_text()
    payload = json.dumps(data, separators=(",", ":"), allow_nan=False).replace("<", "\\u003c")
    dest.write_text(text.replace("/*VIEWER*/", js).replace("/*DATA*/", payload))
    print(dest, dest.stat().st_size, "bytes", len(data["examples"]), "example paths")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUT)
    root = parser.parse_args().output
    render(bundle(root), root / "Paths.html")
