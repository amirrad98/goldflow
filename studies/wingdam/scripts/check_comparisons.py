"""Verify the two gauge windows, paired sensitivity trials, mesh controls and inventories offline."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from scipy.spatial.distance import cdist

from goldflow.hydrology.streamlines import Triangles

if __package__:
    from . import neighbourhoods as near
    from .check_paths import check_flux, check_geometry, check_ledger, check_segments, check_tables
    from .validate_cycles import (
        CASES,
        DEFAULT,
        REACHES,
        STUDY,
        ZONES,
        check_balances,
        close,
        equal,
        require,
    )
else:
    import neighbourhoods as near
    from check_paths import check_flux, check_geometry, check_ledger, check_segments, check_tables
    from validate_cycles import (
        CASES,
        DEFAULT,
        REACHES,
        STUDY,
        ZONES,
        check_balances,
        close,
        equal,
        require,
    )

GRIDS = ("main", "coarse", "fine", "cut")
SEEDS = np.arange(42026, 42042)
HYDRAULIC = [
    "anuga",
    "paths",
    "mixing",
    "smooth",
    "wet_area",
    "rectangular",
    "widening",
    "rect_n035",
    "rect_n055",
    "coarse",
    "cut",
    "fine",
    "strickler",
    "li_liu",
    "paths_coarse",
    "paths_cut",
    "paths_fine",
    "paths_filter",
    "paths_linear",
    "paths_linear_fine",
    "paths_linear_coarse",
    "paths_linear_cut",
]
ADDITIONAL = [
    "paths",
    "paths_fixed",
    "paths_closed",
    "paths_quarter",
    "paths_mineral",
    "paths_filter",
    "paths_linear",
    "paths_linear_fine",
    "paths_linear_coarse",
    "paths_linear_cut",
    "paths_coarse",
    "paths_cut",
    "paths_fine",
    "strickler",
    "li_liu",
]


def verify_inputs(root):
    for folder in (root, root / "rectangular"):
        data = json.loads((folder / "input_sha256.json").read_text())
        require(
            {
                "derived/daily.csv",
                "derived/network.csv",
                "derived/elevation.tif",
                "bed_profiles.csv",
            }
            <= data.keys(),
            "missing study input",
        )
        if folder == root:
            require(
                {"hydro2d/" + key + ".csv" for key in ("fields", "fine", "cut", "coarse")}
                <= data.keys(),
                "missing water inputs",
            )
        for key, value in data.items():
            path = root / key.removeprefix("output/") if key.startswith("output/") else STUDY / key
            equal(hashlib.sha256(path.read_bytes()).hexdigest(), value)


def forcing(folder, early=False):
    daily = pd.read_csv(
        folder / "daily.csv",
        keep_default_na=False,
        na_values={"persistent_n": [""], "persistent_kg": [""]},
    )
    observed = pd.read_csv(STUDY / "derived/daily.csv", keep_default_na=False).set_index("date")
    dates = pd.date_range(
        "1938-05-18" if early else "1939-04-27", periods=28 if early else 35
    ).strftime("%Y-%m-%d")
    sample = observed.loc[dates]
    equal(sample.station, "08KE004")
    equal((sample.flag != "").sum(), 0 if early else 6)
    repeats = 1 if early else 3
    equal(daily.day, np.arange(1, 1 + len(sample) * repeats))
    equal(daily.block, np.repeat(np.arange(1, repeats + 1), len(sample)))
    equal(daily.forcing_date, np.tile(dates, repeats))
    for name in ("station", "flag", "q_m3_s"):
        equal(daily[name], np.tile(sample[name], repeats))
    return daily


def archive(root, grid, linear=False):
    """Use the exported mesh and signed boundary fluxes, without rerunning ANUGA."""
    early = grid == "control1938"
    folder = (
        root / "control1938/paths"
        if early
        else root / "paths"
        if grid == "main"
        else root / "paths" / grid
    )
    if linear:
        folder = root / "paths" / ("linear" if grid == "main" else "linear_" + grid)
    daily = forcing(folder, early)
    flow = root / "flow"
    tab = STUDY / "hydro2d" / ("fields.csv" if grid == "main" else f"{grid}.csv")
    fields = pd.read_csv(tab)
    audit = pd.read_csv(flow / f"{grid}_audit.csv").set_index("q_m3_s")
    equal(audit.index, np.unique(daily.q_m3_s))
    equal(len(audit), 27 if early else 29)
    equal(fields.reach, np.tile(REACHES, len(audit)))
    equal(fields.discharge_m3_s, np.repeat(audit.index, len(REACHES)))
    check_balances(fields, audit, pd.read_csv(flow / f"{grid}_balance.csv"))
    with np.load(flow / ("cells.npz" if grid == "main" else f"{grid}_cells.npz")) as src:
        m = dict(src)
    equal(str(m["crs"]), "EPSG:3157")
    digest = hashlib.sha256(tab.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    equal(str(m["reach_fields_sha256"]), digest)
    logged = pd.read_csv(folder / "hydraulics.csv")
    dates = daily.forcing_date.drop_duplicates()
    equal(logged.forcing_date, np.repeat(dates, len(REACHES)))
    equal(logged.reach, np.tile(REACHES, len(dates)))
    keys = ["discharge_m3_s", "reach"]
    match = fields.set_index(keys).loc[pd.MultiIndex.from_frame(logged[keys])]
    for k in ("depth_m", "velocity_m_s", "shear_pa"):
        close(logged[k], match[k])
    equal(audit.triangles, len(m["cells"]))
    equal(audit.active_cells, m["active"].sum(axis=1))
    check_flux(folder, m, daily)
    # Recompute stress from the archived hydraulic state. Single precision cell
    # snapshots incur rounding in all three independent input arrays.
    h = m["h"].astype(float)
    wet = m["active"]
    require(h[wet] >= 0.01999999, "wet depth")
    momentum = m["hu"].astype(float) ** 2 + m["hv"].astype(float) ** 2
    tau = 9810 * 0.045**2 * momentum[wet] / h[wet] ** (7 / 3)
    np.testing.assert_allclose(tau, m["tau"][wet], rtol=5e-7, atol=1e-7)
    if grid == "cut":
        dz = m["z_dem"] - m["z"]
        require((dz >= -1e-8) & (dz <= 0.3000001), "assumed bed lowering")
        close(dz.max(), 0.30)
    cols = ("x0", "x1", "y0", "y1", "from_m", "to_m")
    net = pd.read_csv(folder / "by_reach.csv", converters=dict.fromkeys(cols, float))
    with np.load(folder / "trajectories.npz") as src:
        t = dict(src)
    rest, same = check_ledger(t, daily)
    s = check_geometry(t, m, net)
    mesh = Triangles(m["xy"], m["cells"], m["s"] < 0, m["s"] >= m["length"])
    mask = np.stack([mesh.route_mask(w) for w in wet])
    equal(mask.sum(axis=1), pd.read_csv(folder / "flux_projection.csv").connected)
    # Disconnected wet pockets and dry cells cannot bury or strip resting grains.
    day = np.searchsorted(m["q"], daily.q_m3_s.to_numpy()[1:])
    inactive = rest[:-1] & ~mask[day[:, None], t["cell"][:-1]]
    for k in ("remobilizations", "cover_m", "burials", "exposures", "distance_m"):
        equal(np.diff(t[k], axis=0)[inactive], 0)
    m["active"] = mask
    segments = check_segments(folder, t, m, daily, linear=linear)
    if not early:
        check_tables(folder, t, rest, same, net, s)
    else:
        simple = forcing(root / grid, True)
        with np.load(root / grid / "trajectories.npz") as ref:
            for name in ("diameter_m", "mass_kg", "release_s"):
                equal(ref[name], t[name])
            _, pers = check_ledger(ref, simple)
            for subdir, pos, kept in [(folder, s, same), (root / grid, ref["distance_m"], pers)]:
                zones = pd.read_csv(subdir / "zones.csv")
                idx = np.minimum(19, (20 * pos[1] / m["length"]).astype(int))
                for k in (1, 5, 27):
                    key = "anchor_n" if k == 1 else f"same_d{k + 1}_n"
                    equal(zones[key], np.bincount(idx[kept[k]], minlength=20))
    print(
        f"{folder.name} passed with {len(audit)} flows, {segments:,} motion segments, {inactive.sum():,} dry or isolated resting intervals, {audit.max_q_error_pct.max():.3f}% max final outlet mismatch"
    )


def check_springs(root):
    out = (
        pd.read_csv(root / "spring_summary.csv").set_index(["year", "routing", "zone"]).sort_index()
    )
    df = pd.read_csv(root / "spring_trials.csv")
    source = pd.read_csv(root / "control1938/zone_trials.csv")
    close(source.max_mass_error_kg, 0, 1e-10)
    keys = ["routing", "seed", "zone"]
    ix = pd.MultiIndex.from_product([["paths", "reach"], SEEDS, ZONES])
    for year, values in [
        (1938, source),
        (
            1939,
            pd.concat(
                [
                    pd.read_csv(root / "zone_trials.csv")
                    .query('scenario == "anuga"')
                    .assign(routing="reach"),
                    pd.read_csv(root / "paths/zone_trials.csv").assign(routing="paths"),
                ]
            ),
        ),
    ]:
        ref = values.set_index(keys).sort_index()
        sample = df[df.year == year].set_index(keys).sort_index()
        equal(sample.index, ix)
        equal(ref.index, ix)
        for k in ("anchor_n", "same_d28_n"):
            equal(sample[k], ref[k])
        require(sample.same_d28_n.between(0, sample.anchor_n), "28-day residence")
    g = df.groupby(["year", "routing", "zone"])
    equal(out.mean_available, g.anchor_n.mean())
    equal(out.mean_stayed, g.same_d28_n.mean())
    close(out.survival, g.same_d28_n.sum() / g.anchor_n.sum().replace(0, np.nan))
    expected = out.mean_stayed.groupby(level=[0, 1]).rank(method="min", ascending=False)
    close(out["rank"], expected.where(out.mean_stayed > 0))


def check_trials(root):
    trials = []
    panels = []
    keys = ["scenario", "seed"]
    for path in (
        root,
        root / "paths",
        root / "paths/controls",
        *[root / "paths" / k for k in GRIDS[1:]],
        root / "paths/linear",
        *[root / "paths" / ("linear_" + k) for k in GRIDS[1:]],
        root / "stress",
    ):

        def read(file, path=path):
            target = path / file
            if path == root / "stress":
                target = root / (
                    "stress_zones.csv" if file == "zone_trials.csv" else "stress_trials.csv"
                )
            data = pd.read_csv(target).rename(columns={"max_mass_error_kg": "mass_error_kg"})
            if path == root / "paths":
                data["scenario"] = "paths"
            return data

        trials.append(read("trials.csv"))
        panels.append(read("zone_trials.csv"))
    runs = pd.concat(trials).set_index(keys).sort_index()
    cells = pd.concat(panels).set_index([*keys, "zone"]).sort_index()
    cases = sorted(CASES.union(ADDITIONAL))
    equal(runs.index, pd.MultiIndex.from_product([cases, SEEDS]))
    equal(cells.index, pd.MultiIndex.from_product([cases, SEEDS, ZONES]))
    close(runs.mass_error_kg, 0, 1e-10)
    totals = cells.groupby(level=keys)
    equal(runs.anchor_n, totals.anchor_n.sum())
    prev = cells.anchor_n
    for day in (28, 35, 105):
        held = cells[f"same_d{day}_n"]
        require(held.between(0, prev), "nonincreasing survival")
        prev = held
        equal(held.groupby(level=keys).sum(), runs[f"persistent_d{day}_n"])
        equal(
            sum(runs[f"{label}_d{day}_n"] for label in ("rest", "moving", "exited", "never_moved")),
            5000,
        )
        if day == 28:
            continue
        tab = (
            pd.read_csv(root / "stability.csv")
            .query("day == @day")
            .set_index(["scenario", "zone"])
            .sort_index()
        )
        per_zone = held.groupby(level=["scenario", "zone"])
        mean = per_zone.mean()
        equal(tab.index, mean.index)
        equal(tab.mean_n, mean)
        equal(tab.seeds, 16)
        close(
            tab.pooled_survival,
            per_zone.sum()
            / cells.anchor_n.groupby(level=["scenario", "zone"]).sum().replace(0, np.nan),
        )
        expected = mean.groupby(level=0).rank(ascending=False, method="min").where(mean > 0)
        close(tab.rank_count, expected)
        ranks = pd.read_csv(root / "hydraulic_ranks.csv").query("day == @day").set_index("zone")
        all_ranks = expected.unstack(level=0)[HYDRAULIC]
        close(ranks[["rank_" + k for k in HYDRAULIC]], all_ranks)
        equal(ranks.cases_top_3, (all_ranks <= 3).sum(axis=1))
        equal(ranks.comparisons, len(HYDRAULIC))
    # Short first-crest reruns must agree with the first three days of long runs.
    early = pd.read_csv(root / "flow/first_crest.csv")
    equal(len(early), 128)
    for (grid, method), g in early.groupby(["case", "routing"]):
        key = (
            ("paths" if grid == "main" else "paths_" + grid)
            if method == "2D paths"
            else ("anuga" if grid == "main" else grid)
        )
        sample = runs.loc[key]
        g = g.set_index("seed").sort_index()
        equal(g.index, SEEDS)
        equal(g.past_r41_3mm, sample.past_r41_3mm_d3)
        equal(g.surface_r41_3mm, sample.r41_surface_3mm_first_crest)
    print(
        f"{len(runs)} complete trials, {len(early)} first-crest runs, {len(HYDRAULIC)} hydraulic cases. Maximum trial residual {runs.mass_error_kg.abs().max():.3g} kg"
    )


def check_storage(root):
    data = pd.read_csv(root / "turnover_trials.csv")
    keys = ["routing", "start", "end", "zone"]
    equal(len(data), 2 * 6 * 20 * 16)
    equal(set(zip(data.start, data.end)), set(itertools.combinations([2, 35, 70, 105], 2)))
    require(not data.duplicated([*keys, "seed"]).any(), "turnover duplicates")
    groups = ["continuous", "reworked", "arrived", "departed", "initial", "final"]
    for col in groups:
        require(data[col + "_n"] >= 0, "inventory counts")
        close(data[col + "_kg"], data[col + "_n"] * 0.0002)
    equal(data.initial_n, data.continuous_n + data.reworked_n + data.departed_n)
    equal(data.final_n, data.continuous_n + data.reworked_n + data.arrived_n)
    summary = pd.read_csv(root / "turnover.csv").set_index(keys).sort_index()
    equal(
        data.groupby(keys)[[col + "_n" for col in groups]].mean(),
        summary[[col + "_n" for col in groups]],
    )
    close(summary.survival, summary.continuous_n / summary.initial_n.replace(0, np.nan))
    for folder in (root, root / "rectangular"):
        df = pd.read_csv(folder / "conditional_slots.csv")
        idx = ["diameter_mm", "shear_fraction", "day"]
        df = df.set_index(idx).sort_index()
        equal(
            df.index,
            pd.MultiIndex.from_product(
                [[0.05, 0.1, 0.5, 1.0, 3.0], np.arange(201) / 200, [35, 70, 105]]
            ),
        )
        for name in ("zero_hazard_length_fraction", "conditional_survival"):
            v = df[name].to_numpy().reshape(5, 201, 3)
            close(v[:, 0], 1)
            require((v >= 0) & (v <= 1 + 1e-12), "bounded survival")
            require(np.diff(v, axis=1) <= 1e-12, "shelter monotonicity")
            require(np.diff(v, axis=2) <= 1e-12, "survival over repeated floods")


def check_observations(root):
    """Match site omissions and width summaries to their study records."""
    zones = pd.read_csv(root / "flow/widths_zones.csv").set_index(["q_m3_s", "zone"]).sort_index()
    t = pd.read_csv(root / "flow/widths_sections.csv")
    equal(len(t), 29 * 580)
    equal(t.groupby("q_m3_s").s_m.nunique(), 580)
    equal(zones.groupby(level=0).sections.sum(), 560)
    equal(zones.groupby(level=0).paired.sum(), 182)
    equal(zones.groupby(level=0).field_sites.sum(), 6)
    equal(zones.loc[(slice(None), [8, 18]), "paired"], 0)
    interior = t[t.interior]
    paired = interior[interior.fwa_width_m.notna()]
    close(
        paired.overlap_fraction,
        paired.overlap_m / (paired.fwa_width_m + paired.wet_width_m - paired.overlap_m),
        2e-9,
    )
    by_zone = interior.groupby(["q_m3_s", "zone"])
    equal(by_zone.fwa_width_m.count(), zones.paired)
    for k, name in (
        ("wet_width_m", "median_wet_m"),
        ("fwa_width_m", "median_atlas_m"),
        ("overlap_fraction", "median_overlap"),
    ):
        close(by_zone[k].median(), zones[name], 2e-9)

    effects = pd.read_csv(root / "site_profiles.csv").set_index("omitted")
    equal(effects.index, pd.read_csv(STUDY / "bed_evidence/channel_samples.csv").sample_id)
    sample = pd.read_csv(root / "site_trials.csv")
    equal(len(sample), 96 * 20)
    equal(sorted(sample.omitted.unique()), effects.index[effects.changed_reaches > 0])
    close(sample.mass_error_kg, 0, 1e-10)
    keys = ["omitted", "routing", "zone"]
    result = pd.read_csv(root / "site_influence.csv").set_index(keys).sort_index()
    equal(len(result), 7 * 2 * 20)
    omit = sample.groupby(keys)
    equal(omit.seed.nunique(), 16)
    altered = result[~result.reused]
    equal(altered.index, omit.size().index)
    for col, label in (
        ("anchor_n", "mean_available"),
        ("same_d35_n", "mean_day35"),
        ("same_d105_n", "mean_day105"),
    ):
        equal(altered[label], omit[col].mean())
    for site in effects.index[effects.changed_reaches == 0]:
        pd.testing.assert_frame_equal(result.loc[site], result.loc[0])
    expected = result.groupby(level=[0, 1]).mean_day105.rank(method="min", ascending=False)
    close(result.rank_count, expected.where(result.mean_day105 > 0))


def check_contours(root):
    locations = pd.read_csv(root / "contour_locations.csv")
    cases = pd.read_csv(root / "contour_zones.csv")
    equal(len(cases), 8 * 20)
    equal(locations.duplicated(["case", "stress", "id"]), False)
    equal(locations.on_face, locations.edge_distance_m <= 1e-7)
    ranks = pd.read_csv(root / "stability.csv").query("day == 105")
    for (grid, stress), table in cases.groupby(["case", "stress"]):
        key = (
            "paths"
            + ("_linear" if stress == "linear" else "")
            + ("_" + grid if grid != "main" else "")
        )
        sample = locations[(locations["case"] == grid) & (locations.stress == stress)]
        n = table.sort_values("zone")
        equal(n.zone, ZONES)
        equal(n.seeds, 16)
        equal(n.stayed_42026, np.bincount(sample.zone, minlength=21)[1:])
        equal(n.on_face_42026, np.bincount(sample.zone[sample.on_face], minlength=21)[1:])
        ref = ranks[ranks.scenario == key].sort_values("zone")
        equal(n["mean"], ref.mean_n)
        close(n["rank"], ref.rank_count)


def check_nearby(root):
    """Recount every centreline disk and spot check grid pixels by pairwise distance."""
    stations = pd.read_csv(root / "nearby_stations.csv")
    zones = pd.read_csv(root / "nearby_zones.csv")
    line = near.route()
    keys = list(near.CASES)
    equal(len(keys), 8)
    equal(len(stations), 580 * 6)
    equal(len(zones), 20 * 6)
    equal(stations.groupby(["day", "radius_m"]).station_m.nunique(), 580)
    points = stations[["x_m", "y_m"]].to_numpy()[:580]
    step = line.length / 580
    coords = np.array([line.interpolate((i + 0.5) * step).coords[0] for i in range(580)])
    close(points, coords)
    close(stations[["x_m", "y_m"]], np.tile(coords, (6, 1)))
    equal(stations.zone, np.tile(np.repeat(ZONES, 29), 6))
    equal(stations.minimum, stations[keys].min(axis=1))
    equal(stations.maximum, stations[keys].max(axis=1))
    group = ["day", "radius_m", "zone"]
    mean = stations.groupby(group)
    table = zones.set_index(group).sort_index()
    close(table.mean_minimum, mean.minimum.mean())
    close(table.mean_maximum, mean.maximum.mean())
    close(table.support_fraction, mean.day2_support.mean())
    equal(table.centres, 29)
    expected = table.groupby(level=[0, 1]).mean_minimum.rank(method="min", ascending=False)
    close(table["rank"], expected.where(table.mean_minimum > 0))
    with rasterio.open(root / "Nearby.tif") as ds:
        equal(ds.count, 60)
        equal(ds.crs.to_epsg(), 3157)
        equal(ds.nodata, -1)
        equal(ds.res, (5, 5))
        # Check pixel centres spread along the channel, plus corners outside it.
        ii, jj = rasterio.transform.rowcol(ds.transform, *coords[::29].T)
        rr = np.r_[ii, 0, ds.height - 1]
        cc = np.r_[jj, 0, ds.width - 1]
        pixels = np.column_stack(rasterio.transform.xy(ds.transform, rr, cc))
        centre = np.vstack([coords, pixels])
        compare = {}
        for d, r in itertools.product(near.DAYS, near.RADII):
            prefix = near.bands(d, r)
            raster = ds.read(
                [ds.descriptions.index(prefix + k) + 1 for k in [*keys, "minimum", "maximum"]]
            )
            equal(raster[-2], raster[:-2].min(axis=0))
            equal(raster[-1], raster[:-2].max(axis=0))
            equal(raster.min(axis=0) < 0, raster.max(axis=0) < 0)
            sub = stations[(stations.day == d) & (stations.radius_m == r)]
            ref = np.vstack([sub[keys].values, raster[:-2, rr, cc].T])
            compare[d, r] = np.maximum(ref, 0)
    for col, key in enumerate(keys):
        cohort = near.records(root, key, line)
        xy = cohort[["x_m", "y_m"]].values
        for i in range(0, len(centre), 32):
            dist = cdist(centre[i : i + 32], xy, metric="sqeuclidean")
            for (d, r), ref in compare.items():
                mask = cohort[f"held_d{d}"].values
                equal(np.count_nonzero((dist <= r**2) & mask, axis=1), ref[i : i + 32, col] * 16)
    print(
        "Verified all 27,840 station counts and 1,056 raster samples against resident coordinates"
    )


def audit(root):
    verify_inputs(root)
    for grid in (*GRIDS, "control1938"):
        archive(root, grid)
    for grid in GRIDS:
        archive(root, grid, linear=True)
    check_springs(root)
    check_observations(root)
    check_contours(root)
    check_nearby(root)
    check_storage(root)
    check_trials(root)
    print("PASS across grids, springs, scenarios, inventories and conditional bedrock retention")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=DEFAULT)
    audit(p.parse_args().output)
