"""Offline consistency checks for delivered Wingdam results. No solver or raw files needed."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from numpy.testing import assert_array_equal as equal
from pyproj import Transformer

STUDY = Path(__file__).resolve().parents[1]
DEFAULT = STUDY.parents[1] / "outputs/wingdam_cycles"
ZONES = np.arange(1, 21)
REACHES = np.arange(193)
DAYS = np.arange(1, 106)
DESIGNS = """
anuga rectangular no_exchange closed quarter_open stable_only half_layer two_layers
half_contact double_contact mineral mineral_2mm alternate bars uniform fixed_sites
each_rise local_scour short_release distributed mixing smooth wet_area interpolated cut coarse fine
widening rect_n035 rect_n055
"""
CASES = frozenset(DESIGNS.split())


def require(ok, label):
    if not np.all(ok):
        raise ValueError(f"Failed audit: {label}")


def close(a, b, atol=1e-9):
    np.testing.assert_allclose(a, b, rtol=1e-10, atol=atol, equal_nan=True)


def check_sites():
    """Reproject both coordinate pairs and project directly onto every line segment."""
    sites = pd.read_csv(STUDY / "bed_evidence/channel_samples.csv")
    net = pd.read_csv(STUDY / "derived/network.csv")
    equal(net.reach, REACHES)
    equal(sites.sample_id, [48298, 59503, 59504, 59505, 59506, 59507])
    require((sites.stream_class == "Primary") & (sites.bedrock_exposed == "No"), "site evidence")
    a = net[["x0", "y0"]].to_numpy()
    v = net[["x1", "y1"]].to_numpy() - a
    length = np.linalg.norm(v, axis=1)
    for crs, x, y, flag, station in (
        (26910, sites.east_raw, sites.north_raw, "inside_width", "station_m"),
        (
            4326,
            sites.longitude_raw,
            sites.latitude_raw,
            "alternate_inside_width",
            "alternate_station_m",
        ),
    ):
        xy = np.column_stack(
            Transformer.from_crs(crs, 3157, always_xy=True).transform(x, y, errcheck=True)
        )
        delta = xy[:, None, :] - a
        frac = np.clip((delta * v).sum(axis=2) / length**2, 0, 1)
        distance = np.linalg.norm(delta - frac[:, :, None] * v, axis=2)
        nearest = distance.argmin(axis=1)
        s = net.station_start_m.to_numpy() + frac * length
        close(s[np.arange(len(xy)), nearest], sites[station], atol=0.02)
        equal((2 * distance <= net.width_m.to_numpy()).any(axis=1), sites[flag])
        if crs == 26910:
            close(xy, sites[["x", "y"]], atol=0.02)
            equal(nearest, sites.reach)
    require(sites.inside_width.all() and sites.alternate_inside_width.sum() == 5, "site membership")
    return net


def check_parcels(folder, net):
    daily = pd.read_csv(folder / "daily.csv")
    parcels = pd.read_csv(folder / "parcels.csv")
    with np.load(folder / "trajectories.npz", allow_pickle=False) as f:
        t = dict(f)
    mass = t["mass_kg"]
    states = t["states"]
    dist = t["distance_m"]
    reach = t["reach"]
    cover = t["cover_m"]
    n = len(mass)
    equal(daily.day, DAYS)
    equal(daily.block, np.repeat([1, 2, 3], 35))
    equal(
        daily.forcing_date, np.tile(pd.date_range("1939-04-27", periods=35).strftime("%Y-%m-%d"), 3)
    )
    equal(t["times_s"], DAYS * 86400)
    equal(states.shape, (len(DAYS), n))
    equal(parcels.id, np.arange(n))
    close(parcels.mass_kg, mass)
    close(parcels.diameter_mm, 1000 * t["diameter_m"])
    require((mass > 0) & np.isfinite(mass), "parcel weights")
    require((reach >= 0) & (reach < len(net)), "reach bounds")
    require((cover >= 0) & np.isfinite(cover), "cover depth")
    require(np.diff(dist, axis=0) >= -1e-8, "forward routing")
    close(net.station_start_m.to_numpy()[reach] + t["offset_m"], dist)
    equal(states == 0, t["release_s"] >= t["times_s"][:, None])
    equal(states == 4, cover > 0)
    equal(np.maximum.accumulate(states == 5, axis=0), states == 5)
    close(dist[states == 5], net.station_end_m.iloc[-1])
    for key in ("rock", "captures", "escapes"):
        equal(t[key], 0)
    initial = (states == 3) & (dist == 0)
    rest = np.isin(states, [3, 4]) & (dist > 0)
    categories = {
        "never_moved": initial,
        "unreleased": states == 0,
        "moving": np.isin(states, [1, 2]),
        "surface": (states == 3) & (dist > 0),
        "buried": cover > 0,
        "rock": t["rock"],
        "exited": states == 5,
    }
    equal(sum(v.astype(int) for v in categories.values()), 1)
    for key, mask in categories.items():
        equal(daily[key + "_n"], mask.sum(axis=1))
        close(daily[key + "_kg"], mask @ mass)
    close(daily.mass_error_kg, 0, atol=mass.sum() * 1e-10)
    equal(daily.rest_n, rest.sum(axis=1))
    equal(t["burials"] - t["exposures"], cover > 0)
    equal(t["depositions"] - t["remobilizations"], initial | rest)
    # Subtract first rest and pickup separately from the raw per-ID state transitions.
    first = np.diff(initial.astype(int), axis=0, prepend=0)
    equal(daily.initial_placements, (first > 0).sum(axis=1))
    equal(daily.first_pickups, (first < 0).sum(axis=1))
    for key in (
        "depositions",
        "remobilizations",
        "burials",
        "exposures",
        "entries",
        "captures",
        "escapes",
    ):
        events = np.diff(t[key], axis=0, prepend=0)
        if key == "depositions":
            events -= first > 0
        if key == "remobilizations":
            events -= first < 0
        require(events >= 0, key)
        equal(daily[key], events.sum(axis=1))
    equal((daily.depositions - daily.remobilizations).cumsum(), daily.rest_n)
    # Continuous ID survival from day 2, including moves within the same reach.
    same = rest & (reach == reach[1]) & (t["remobilizations"] == t["remobilizations"][1])
    same[0] = False
    same[1:] = np.logical_and.accumulate(same[1:], axis=0)
    require(pd.isna(daily.persistent_n.iloc[0]), "pre-anchor survival")
    equal(daily.persistent_n.iloc[1:], same[1:].sum(axis=1))
    close(daily.persistent_kg.iloc[1:], same[1:] @ mass)
    equal(parcels.resting_before, same[1])
    by_reach = pd.read_csv(folder / "by_reach.csv")
    equal(by_reach.reach, REACHES)
    for b, day in enumerate((35, 70, 105), 1):
        equal(parcels[f"same_day{day}"], same[day - 1])
        for key, mask in (("same", same[day - 1]), ("rest", rest[day - 1])):
            idx = reach[day - 1, mask]
            equal(by_reach[f"{key}_b{b}_n"], np.bincount(idx, minlength=len(net)))
            close(
                by_reach[f"{key}_b{b}_kg"], np.bincount(idx, weights=mass[mask], minlength=len(net))
            )
    equal(parcels.final_state, states[-1])
    close(parcels.final_distance_m, dist[-1])
    check_zones(folder, net, rest, same, cover, parcels, dist)
    return daily, n


def check_zones(folder, net, rest, same, cover, p, dist):
    zones = pd.read_csv(folder / "zones.csv")
    byday = pd.read_csv(folder / "zone_days.csv").sort_values(["day", "zone", "diameter_mm"])
    equal(zones.zone, ZONES)
    edges = np.linspace(0, net.station_end_m.iloc[-1], 21)
    close(zones.from_m, edges[:-1])
    close(zones.to_m, edges[1:])
    sizes, grain = np.unique(p.diameter_mm, return_inverse=True)
    equal(
        byday[["day", "zone", "diameter_mm"]],
        pd.MultiIndex.from_product([DAYS, ZONES, sizes]).to_frame(index=False),
    )
    zone = np.searchsorted(edges[1:-1], dist, side="right")
    labels = (np.arange(len(DAYS))[:, None] * 20 + zone) * len(sizes) + grain
    sorting = pd.read_csv(folder / "sizes.csv").sort_values(["day", "diameter_mm"])
    for name, mask in (("rest", rest), ("buried", cover > 0), ("persistent", same)):
        counts = np.bincount(labels[mask], minlength=len(byday))
        equal(byday[name + "_n"].fillna(0), counts)
        cube = counts.reshape(len(DAYS), 20, -1)
        sums = cube.sum(axis=2)
        equal(sorting[name + "_n"], cube.sum(axis=1)[np.unique(sorting.day) - 1].ravel())
        if name == "persistent":
            equal(zones.anchor_n, sums[1])
        if name != "buried":
            for day in (3, 16, 20, 28, 29, 35, 70, 105):
                key = "same" if name == "persistent" else "rest"
                equal(zones[f"{key}_d{day}_n"], sums[day - 1])


def check_trials(folder, n):
    runs = pd.read_csv(folder / "trials.csv")
    zones = pd.read_csv(folder / "zone_trials.csv")
    scores = pd.read_csv(folder / "sensitivity.csv").set_index("scenario")
    require(
        scores.index.is_unique and set(runs.scenario) == set(scores.index) == CASES,
        "named sensitivity cases",
    )
    seeds = runs.seed.unique()
    require(len(seeds) >= 2, "multiple seeds")
    keys = ["scenario", "seed"]
    require(
        not runs.duplicated(keys).any() and len(runs) == len(CASES) * len(seeds), "paired trials"
    )
    require(
        not zones.duplicated([*keys, "zone"]).any()
        and set(zones.zone) == set(ZONES)
        and len(zones) == 20 * len(runs),
        "zone trials",
    )
    totals = zones.groupby(keys).sum().loc[pd.MultiIndex.from_frame(runs[keys])]
    equal(totals.anchor_n, runs.anchor_n)
    close(runs.mass_error_kg, 0)
    previous = runs.anchor_n
    for day in (35, 70, 105):

        def counts(k, day=day):
            return runs[f"{k}_d{day}_n"]

        equal(sum(counts(k) for k in ("moving", "rest", "exited", "never_moved")), n)
        kept = counts("persistent")
        require((kept >= 0) & (kept <= previous) & (kept <= counts("rest")), "trial persistence")
        previous = kept
        if day != 70:
            equal(totals[f"same_d{day}_n"], kept)
            group = kept.groupby(runs.scenario)
            for stat in ("min", "mean", "max"):
                close(scores[f"d{day}_{stat}_n"], group.agg(stat).loc[scores.index])
            close(
                scores[f"d{day}_survival"],
                (group.sum() / runs.groupby("scenario").anchor_n.sum()).loc[scores.index],
            )
    equal(scores.seeds, len(seeds))


def check_flow(folder, daily):
    audit = pd.read_csv(folder / "flow/main_audit.csv").set_index("q_m3_s")
    logs = pd.read_csv(folder / "flow/main_balance.csv")
    water = pd.read_csv(folder / "hydraulics.csv")
    qs = np.unique(daily.q_m3_s)
    equal(len(qs), 29)
    equal(np.sort(audit.index), qs)
    equal(np.unique(logs.q_m3_s), qs)
    equal(np.tile(daily.q_m3_s[:35], 3), daily.q_m3_s)
    equal(water.reach, np.tile(REACHES, 35))
    equal(water.discharge_m3_s, np.repeat(daily.q_m3_s[:35], len(REACHES)))
    equal(water.forcing_date, np.repeat(daily.forcing_date[:35].to_numpy(), len(REACHES)))
    values = water[["velocity_m_s", "depth_m", "shear_pa"]].to_numpy()
    require(np.isfinite(values) & (values > 0), "wet reaches")
    check_balances(water, audit, logs)


def check_balances(water, audit, logs):
    """Reconstruct volume change and discharge from signed cumulative flux."""
    equal(np.unique(water.discharge_m3_s), audit.index)
    equal(np.unique(logs.q_m3_s), audit.index)
    for q, g in logs.groupby("q_m3_s"):
        row = audit.loc[q]
        end = g.iloc[-1]
        require(
            g.t_s.iloc[0] == 0 and end.t_s >= 2040 and (np.diff(g.t_s) > 0).all(), "solver clock"
        )
        close(g.source_m3, g.t_s * q)
        close(g.outflow_m3_s.iloc[1:], -np.diff(g.boundary_m3) / np.diff(g.t_s))
        residual = g.volume_m3 - g.volume_m3.iloc[0] - g.boundary_m3 - g.source_m3
        close(residual, g.error_m3)
        close(row.max_q_error_pct, 100 * (g.tail(3).outflow_m3_s / q - 1).abs().max())
        close(row.normalized_volume_change, g.tail(3).l1_volume_fraction.max())
        close(row.total_m3, end.volume_m3)
        close(row.peak_abs_error_m3, residual.abs().max())
        close(row.outflow_m3_s, end.outflow_m3_s)
        close(row.shear_median_pa, water.loc[water.discharge_m3_s == q, "shear_pa"].median())
        require(residual.abs().max() < 1e-7 * end.source_m3, "water budget")
        require((g.tail(3).outflow_m3_s / q - 1).abs() < 0.005, "outlet stability")
        require(g.tail(3).l1_volume_fraction < 0.01, "storage stability")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT)
    out = parser.parse_args().output
    frame, count = check_parcels(out, check_sites())
    check_trials(out, count)
    check_flow(out, frame)
    print(
        f"PASS: {count} parcel histories, 105 days, 20 zones, {len(CASES)} designs, 29 flows, 193 reaches"
    )
