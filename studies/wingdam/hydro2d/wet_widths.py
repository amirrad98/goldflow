"""Screen the main-grid footprints against the existing Wingdam transects and BC river map."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import shapely as shp
from scipy.ndimage import gaussian_filter1d
from shapely.geometry import shape

if __package__:
    from .coupling import OUT, ROOT
else:
    from coupling import OUT, ROOT

DATA = ROOT / "derived"
HALF = 45.0


def transects():
    """Reuse channel.py's smoothed section normals but project stations onto the actual chords."""
    net = pd.read_csv(DATA / "network.csv")
    df = pd.read_csv(DATA / "cross_sections.csv")
    xy = df[["x", "y"]].to_numpy()
    route = shp.LineString([*zip(net.x0, net.y0, strict=True), (net.x1.iloc[-1], net.y1.iloc[-1])])
    s = shp.line_locate_point(route, shp.points(xy))
    if not (
        np.all(np.diff(s) > 0)
        and np.allclose(s[::3], np.r_[0, net.station_end_m], atol=1e-6, rtol=0)
    ):
        raise ValueError("Transect stations cannot be aligned to reach geometry")
    tangent = np.gradient(gaussian_filter1d(xy, 1.6, axis=0), axis=0)
    normal = tangent[:, ::-1] * [1, -1] / np.linalg.norm(tangent, axis=1)[:, None]
    lines = shp.linestrings(np.stack([xy - HALF * normal, xy + HALF * normal], axis=1))
    table = df[["s_m", "x", "y", "span_0.35m", "fwa_width_m"]].copy()
    table["station_m"] = s
    table["reach"] = np.searchsorted(net.station_end_m, s, side="right").clip(max=len(net) - 1)
    table["interior"] = (s >= HALF) & (s <= route.length - HALF)
    return table, xy, normal, lines


def span(footprint, xy, normal, lines):
    """Signed endpoints of the interval nearest the centre, allowing 10 cm per channel.py."""
    limits = np.full((len(lines), 2), np.nan)
    for i, intersection in enumerate(shp.intersection(lines, footprint)):
        parts = [p for p in shp.get_parts(intersection) if p.distance(shp.Point(xy[i])) < 0.1]
        if parts:
            points = shp.get_coordinates(max(parts, key=lambda p: p.length))
            signed = (points - xy[i]) @ normal[i]
            limits[i] = [signed.min(), signed.max()]
    return limits[:, 0], limits[:, 1], np.max(abs(limits), axis=1) >= HALF - 1e-6


def snapshots(path):
    """The export stores the feed-connected wet mask at each measured flow."""
    with np.load(path) as src:
        m = {k: src[k] for k in ("xy", "cells", "origin", "active", "areas", "s", "length", "q")}
    daily = pd.read_csv(DATA / "daily.csv")
    np.testing.assert_array_equal(
        m["q"], np.unique(daily.loc[daily.date.between("1939-04-27", "1939-05-31"), "q_m3_s"])
    )
    inside = (m["s"] >= 0) & (m["s"] < m["length"])
    tri = shp.polygons((m["xy"] + m["origin"])[m["cells"]])
    for q, wet in zip(m["q"], m["active"], strict=True):
        active = wet & inside
        water = shp.coverage_union_all(tri[active])
        if not water.is_valid or not np.isclose(water.area, m["areas"][active].sum(), rtol=1e-8):
            raise ValueError("Invalid triangle footprint")
        yield q, water


def compare(archive: Path, output: Path):
    table, xy, normal, lines = transects()
    rivers = json.loads((DATA / "fwarivers.json").read_text())
    if rivers["crs"] != "EPSG:3157":
        raise ValueError("Mismatch between mapped and simulated CRS")
    atlas = shp.union_all([shape(f["geometry"]) for f in rivers["features"]])
    lo, hi, table["fwa_clipped"] = span(atlas, xy, normal, lines)
    np.testing.assert_allclose(hi - lo, table.fwa_width_m, equal_nan=True, rtol=0, atol=1e-6)
    samples = pd.read_csv(ROOT / "bed_evidence/channel_samples.csv")
    if set(samples.crs) != {"EPSG:3157"}:
        raise ValueError("Sample CRS mismatch")
    sites = shp.points(samples.x, samples.y)
    summary = []
    rows = []
    for q, water in snapshots(archive):
        left, right, capped = span(water, xy, normal, lines)
        overlap = np.maximum(0, np.minimum(hi, right) - np.maximum(lo, left))
        width = right - left
        if not np.isfinite(width[table.interior]).all():
            raise ValueError("Interior transect misses the simulated central flow")
        frame = table.assign(
            q_m3_s=q,
            wet_width_m=width,
            wet_clipped=capped,
            overlap_m=overlap,
            overlap_fraction=overlap / (width + hi - lo - overlap),
        )
        rows.append(frame)
        inner = frame[frame.interior]
        pair = inner.dropna(subset=["fwa_width_m"])
        full = pair[~(pair.fwa_clipped | pair.wet_clipped)]
        summary.append(
            {
                "q_m3_s": q,
                "interior_n": len(inner),
                "wet_median_m": inner.wet_width_m.median(),
                "lidar_median_m": inner["span_0.35m"].median(),
                "clipped_n": inner.wet_clipped.sum(),
                "paired_n": len(pair),
                "paired_wet_median_m": pair.wet_width_m.median(),
                "paired_fwa_median_m": pair.fwa_width_m.median(),
                "paired_median_abs_difference_m": (pair.wet_width_m - pair.fwa_width_m)
                .abs()
                .median(),
                "paired_median_overlap": pair.overlap_fraction.median(),
                "uncensored_n": len(full),
                "uncensored_median_overlap": full.overlap_fraction.median(),
                "sites_in_footprint": shp.covers(water, sites).sum(),
            }
        )
    output.mkdir(exist_ok=True, parents=True)
    sections = pd.concat(rows, ignore_index=True)
    sections["zone"] = np.minimum(
        20, 1 + (20 * sections.station_m / table.station_m.iloc[-1]).astype(int)
    )
    sections.to_csv(output / "widths_sections.csv", index=False, float_format="%.9f")
    zones = (
        sections[sections.interior]
        .groupby(["q_m3_s", "zone"])
        .agg(
            sections=("station_m", "size"),
            paired=("fwa_width_m", "count"),
            median_wet_m=("wet_width_m", "median"),
            median_atlas_m=("fwa_width_m", "median"),
            median_overlap=("overlap_fraction", "median"),
            clipped_wet=("wet_clipped", "sum"),
            clipped_atlas=("fwa_clipped", "sum"),
        )
        .reset_index()
    )
    if not (zones.groupby("q_m3_s").size() == 20).all():
        raise ValueError("Missing model sections in reporting zone")
    samples["zone"] = 1 + (20 * samples.station_m / table.station_m.iloc[-1]).astype(int)
    zones["field_sites"] = zones.zone.map(samples.groupby("zone").size()).fillna(0).astype(int)
    zones.to_csv(output / "widths_zones.csv", index=False, float_format="%.9f")
    result = pd.DataFrame(summary)
    result.to_csv(output / "widths_summary.csv", index=False, float_format="%.9f")
    print(result.round(4).to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=OUT / "flow/cells.npz")
    parser.add_argument("--output", type=Path, default=OUT / "flow")
    args = parser.parse_args()
    compare(args.input, args.output)
