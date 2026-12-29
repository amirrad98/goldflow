"""Check hydraulic footprints at image transects without matching stages across years."""

import sys

import numpy as np
import pandas as pd
import shapely as sh
from water_fields import HERE, OUT, PRIOR, STUDY

sys.path.insert(0, str(STUDY))
from hydro2d.coupling import Corridor

EVIDENCE = OUT / "observations"


def locations():
    df = pd.read_csv(HERE / "rock/technical.csv")
    df = df[df.section.between(7, 12)].reset_index(drop=True)
    np.testing.assert_array_equal(df.groupby("zone").size(), [6, 6])
    plan = pd.read_csv(HERE / "water/seismic_spans.csv")
    join = df.merge(plan, on=["zone", "section"], suffixes=("", "_seismic"), validate="one_to_one")
    np.testing.assert_allclose(join.station_m, join.station_m_seismic, rtol=0, atol=0.001)
    np.testing.assert_allclose(join.optical_span_m, join.optical_span_m_seismic, rtol=0, atol=0.001)
    df = df.merge(
        plan[["zone", "section", "mapped_span_m"]],
        on=["zone", "section"],
        how="left",
        validate="one_to_one",
    )
    coords = np.stack([df[["x0_m", "y0_m"]], df[["x1_m", "y1_m"]]], axis=1)
    np.testing.assert_allclose(coords.mean(axis=1), df[["x_m", "y_m"]], rtol=0, atol=0.001)
    np.testing.assert_allclose(
        coords[:, 1] - coords[:, 0], 140 * df[["ux", "uy"]], rtol=0, atol=0.001
    )
    strip = pd.read_csv(HERE / "terrain/single_strips.csv")
    idx = np.abs(df.station_m.to_numpy()[:, None] - strip.station_m.to_numpy()).argmin(axis=1)
    # Auxiliary, nearby checks. These bins have different normals and sample supports.
    df["nearest_strip_station_m"] = strip.station_m.to_numpy()[idx]
    for target in (0.5, 0.75, 0.9):
        col = f"low_single_{target:g}_0.35_m"
        df[col] = strip[col].to_numpy()[idx]
    return df, sh.linestrings(coords)


def intervals(geometry, lines):
    tri = sh.polygons((geometry["xy"] + geometry["origin"])[geometry["cells"]])
    rows, ids = sh.STRtree(tri).query(lines, predicate="intersects")
    pairs = sh.intersection(lines[rows], tri[ids])
    xs = sh.line_locate_point(lines[rows], sh.get_point(pairs, 0)) - 70
    ys = sh.line_locate_point(lines[rows], sh.get_point(pairs, -1)) - 70
    by_section = []
    for j in range(len(lines)):
        use = (j == rows) & (sh.length(pairs) > 1e-8)
        idx = ids[use]
        low = np.minimum(xs, ys)[use]
        high = np.maximum(xs, ys)[use]
        order = np.argsort(low)
        np.testing.assert_allclose(high[order][:-1], low[order][1:], atol=1e-6)
        by_section.append((idx[order], low[order], high[order]))
    return by_section


def spans(sections, wet, h):
    for ids, a, b in sections:
        mask = wet[ids]
        valid = np.flatnonzero(mask)
        if not len(valid):
            yield (0, np.nan, np.nan, 0, np.nan, np.nan)
            continue
        ks = np.split(valid, np.where(np.diff(valid) > 1)[0] + 1)
        lk, rk = min(((a[run[0]], b[run[-1]]) for run in ks), key=lambda p: max(p[0], -p[1], 0))
        width = rk - lk if lk <= 0 <= rk else 0
        yield (
            width,
            lk,
            rk,
            (b[mask] - a[mask]).sum(),
            h[ids[mask]].max(),
            np.average(h[ids[mask]], weights=b[mask] - a[mask]),
        )


def build():
    df, lines = locations()
    main = OUT / "flow/cells.npz"
    EVIDENCE.mkdir(parents=True, exist_ok=True)
    with np.load(main) as f:
        geom = {k: f[k] for k in ("xy", "cells", "origin", "feed", "edge_i", "s", "length")}
    tests = intervals(geom, lines)
    c = Corridor(geom)
    trials = []

    def add(source, surface, q, wet, h):
        results = list(spans(tests, wet, h))
        tab = pd.DataFrame(
            results,
            columns=[
                "continuous_width_m",
                "nearest_min_m",
                "nearest_max_m",
                "total_width_m",
                "max_depth_m",
                "mean_depth_m",
            ],
        )
        r = pd.concat([df, tab], axis=1).assign(surface=surface, query=source, q_m3_s=q)
        r["model_minus_optical_m"] = r.continuous_width_m - r.optical_span_m
        r["common_length_m"] = np.maximum(
            0,
            np.minimum(r.end_offset_m, r.nearest_max_m)
            - np.maximum(r.start_offset_m, r.nearest_min_m),
        )
        r.loc[r.continuous_width_m == 0, "common_length_m"] = 0.0
        trials.append(r)

    with np.load(OUT / "september/depths_m.npz") as f:
        for key in f:
            surface, q = key.split("_")
            h = f[key]
            add("September 1938 range", surface, float(q), c.connected(h), h)
    for surface, path in [
        ("area", main),
        ("point", PRIOR / "flow/cells.npz"),
        ("relief", OUT / "flow/relief_cells.npz"),
    ]:
        with np.load(path) as f:
            for k in ("xy", "cells", "origin"):
                np.testing.assert_array_equal(f[k], geom[k])
            for q, wet, h in zip(f["q"], f["active"], f["h"], strict=True):
                add("Spring 1939", surface, q, wet, h)
    for surface in ("area", "relief"):
        with np.load(OUT / f"june1987/{surface}_cells.npz") as f:
            for k in ("xy", "cells", "origin"):
                np.testing.assert_array_equal(f[k], geom[k])
            np.testing.assert_array_equal(f["q"], [3.95, 4.7])
            for q, wet, h in zip(f["q"], f["active"], f["h"], strict=True):
                add("June 1987 spot flow", surface, q, wet, h)
    all_obs = pd.concat(trials, ignore_index=True)
    all_obs.to_csv(EVIDENCE / "transects.csv", index=False, float_format="%.10g")
    group = all_obs.groupby(["zone", "query", "surface", "q_m3_s"])
    result = group.agg(
        samples=("section", "size"),
        image_median_m=("optical_span_m", "median"),
        mapped_median_m=("mapped_span_m", "median"),
        image_low_m=("strict_m", "median"),
        image_high_m=("loose_m", "median"),
        low_single_median_m=("low_single_0.75_0.35_m", "median"),
        model_median_m=("continuous_width_m", "median"),
        total_width_median_m=("total_width_m", "median"),
        max_depth_median_m=("max_depth_m", "median"),
        median_difference_m=("model_minus_optical_m", "median"),
        overlap_median_m=("common_length_m", "median"),
    ).reset_index()
    result.to_csv(EVIDENCE / "spans.csv", index=False, float_format="%.10g")
    print(result[result.q_m3_s.isin([0.51, 7.99, 49.3])].round(3).to_string(index=False))
    df.to_csv(EVIDENCE / "image_sections.csv", index=False, float_format="%.11g")


if __name__ == "__main__":
    build()
