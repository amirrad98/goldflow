"""Compare model sections with historical mapping at 24 fixed stations.

Wet lengths integrate individual overlapping triangles and can include side channels.
Missing image readings stay null. Only simulated depths carry vertical values.
"""

import json

import numpy as np
import pandas as pd
import shapely as sh
from measurements import EVIDENCE, OUT, STUDY, Corridor, intervals, locations, spans
from terrain.catalog import route_and_zones

BASE, OTHER = "area", "relief"


def stations():
    # Twelve equal subreaches, sampled at their midpoints. The positive normal
    # points left, looking downstream. Estimate the tangent over a 30 m chord.
    route, _ = route_and_zones()
    sections = pd.DataFrame(
        {"zone": np.repeat([8, 18], 12), "section": np.tile(np.arange(1, 13), 2)}
    )
    s = (sections.zone - 1 + (sections.section - 0.5) / 12).to_numpy() * route.length / 20

    def xy(at):
        return sh.get_coordinates(sh.line_interpolate_point(route, at))

    centers = xy(s)
    d = xy(s + 15) - xy(s - 15)
    normal = np.column_stack([-d[:, 1], d[:, 0]]) / np.linalg.norm(d, axis=1)[:, None]
    sections["station_m"] = s
    sections[["x_m", "y_m"]] = centers
    sections[["ux", "uy"]] = normal
    lines = sh.linestrings(
        centers[:, None, :] + np.array([-70.0, 70.0])[:, None] * normal[:, None, :]
    )
    images, cuts = locations()
    part = sections.section >= 7
    np.testing.assert_allclose(sh.hausdorff_distance(cuts, lines[part]), 0, atol=1e-6)
    columns = [
        "zone",
        "section",
        "optical_span_m",
        "strict_m",
        "loose_m",
        "start_offset_m",
        "end_offset_m",
    ]
    sections = sections.merge(images[columns], how="left", on=columns[:2], validate="one_to_one")
    data = pd.read_csv(STUDY / "survey_update/banks/sections.csv").sort_values(columns[:2])
    assert len(data) == 24
    for name in ["zone", "section", "x_m", "y_m", "station_m", "ux", "uy"]:
        np.testing.assert_allclose(sections[name], data[name], rtol=0, atol=1e-5)
    for name in ["bank_span_m", "midpoint_offset_m"]:
        sections[name] = data[name].to_numpy()
    assert sections.bank_span_m.gt(0).all() and sections.optical_span_m.notna().sum() == 12
    return sections, lines


def inputs(grid, complete=True):
    """One field per bed and distinct discharge. Reject disagreements at shared flows."""
    corridor = Corridor(grid)
    event = pd.read_csv(OUT / "flow/aligned_gauge.csv", keep_default_na=False)
    with np.load(OUT / "september/depths_m.npz") as source:

        def available(bed):
            return {float(k.split("_")[1]) for k in source if k.startswith(bed + "_")}

        low = sorted(available(BASE).intersection(available(OTHER)))
    records = {}
    for surface in (BASE, OTHER):
        fields = {}
        suffix = "relief_" if surface == OTHER else ""
        prefix = "relief" if surface == OTHER else "aligned"
        archives = [
            ("daily", OUT / f"flow/{suffix}cells.npz"),
            ("visit", OUT / f"june1987/{surface}_cells.npz"),
        ]
        if complete:
            for year in (1938, 1940):
                archives.append(("daily", OUT / f"flow/{prefix}{year}_cells.npz"))
        for j, (group, path) in enumerate(archives):
            with np.load(path) as f:
                for k, column in grid.items():
                    np.testing.assert_array_equal(column, f[k])
                if j == 0:
                    z = f["z"]
                    np.testing.assert_array_equal(
                        f["q"], np.unique(event.loc[event.window == 1939, "q_m3_s"])
                    )
                else:
                    np.testing.assert_allclose(z, f["z"], atol=1e-9, rtol=0)
                for q, h, wet in zip(f["q"], f["h"], f["active"], strict=True):
                    value = np.where(wet, h, 0)
                    if q in fields:
                        assert fields[q][0] == group
                        np.testing.assert_array_equal(fields[q][1], value)
                    fields[q] = (group, value)
        with np.load(OUT / "september/depths_m.npz") as source:
            for q in low:
                assert q not in fields
                h = source[f"{surface}_{q:.3f}"]
                fields[q] = ("low", np.where(corridor.connected(h), h, 0))
        records[surface] = z, fields
    qs = sorted(fields)
    options = []
    for q in qs:
        group = fields[q][0]
        assert group == records[BASE][1][q][0]
        if group == "low":
            label = {
                0.379: "September minimum",
                0.464: "Unflagged median",
                0.510: "September median",
                0.609: "September maximum",
            }[q] + " · 1938"
        elif group == "visit":
            label = "16 Jun 1987 · site " + ("2" if q == 3.95 else "3")
        else:
            dates = event[event.q_m3_s == q]
            first = dates.iloc[0]
            label = pd.Timestamp(first.date).strftime("%d %b %Y")
            if first.flag:
                label += " · estimated"
            if len(dates) > 1:
                label += f" + {len(dates) - 1} more"
        options.append({"q": float(q), "label": label})
    assert len(qs) == (84 if complete else 34) and 0.510 in qs and 49.3 in qs
    return records, options


def metrics(frame, cuts, records):
    """Cross-section measurements referenced to the model axis, separate from mapped banks."""
    trials = []
    for bed, (_, fields) in records.items():
        for q, (kind, h) in fields.items():
            df = frame.copy()
            df[
                [
                    "continuous_width_m",
                    "nearest_min_m",
                    "nearest_max_m",
                    "total_width_m",
                    "max_depth_m",
                    "mean_depth_m",
                ]
            ] = list(spans(cuts, h > 0, h))
            df["surface"] = bed
            df["q_m3_s"] = q
            df["series"] = kind
            df["axis_minus_bank_m"] = df.continuous_width_m - df.bank_span_m
            df["total_minus_bank_m"] = df.total_width_m - df.bank_span_m
            # Include every connected wet interval, even if disconnected on this cut.
            inside = []
            for r, (ids, a, b) in zip(frame.itertuples(), cuts, strict=True):
                lo = r.midpoint_offset_m - r.bank_span_m / 2
                hi = r.midpoint_offset_m + r.bank_span_m / 2
                wet = h[ids] > 0
                inside.append(np.maximum(0, np.minimum(hi, b[wet]) - np.maximum(lo, a[wet])).sum())
            df["common_m"] = inside
            assert (df.common_m <= np.minimum(df.total_width_m, df.bank_span_m) + 1e-6).all()
            df["jaccard_pct"] = (
                100 * df.common_m / (df.total_width_m + df.bank_span_m - df.common_m)
            )
            trials.append(df)
    return pd.concat(trials, ignore_index=True).sort_values(
        ["zone", "section", "surface", "q_m3_s"]
    )


def profiles(complete=True):
    frame, lines = stations()
    with np.load(OUT / "flow/cells.npz") as source:
        grid = {k: source[k] for k in ("xy", "cells", "origin", "s", "length", "feed", "edge_i")}
    cuts = intervals(grid, lines)
    records, options = inputs(grid, complete)
    qs = [row["q"] for row in options]
    trials = metrics(frame, cuts, records)
    keys = ["zone", "section", "surface", "q_m3_s"]
    references = trials.set_index(keys)
    prior = pd.read_csv(EVIDENCE / "transects.csv")
    prior = prior[(prior.surface.isin(records)) & prior.q_m3_s.isin(qs)].set_index(keys)
    assert len(prior) == 12 * 34 * 2
    for k in ["continuous_width_m", "total_width_m", "max_depth_m"]:
        np.testing.assert_allclose(prior[k], references.loc[prior.index, k], rtol=0, atol=1e-5)
    sections = []
    for (_, r), (ids, a, b) in zip(frame.iterrows(), cuts, strict=True):
        data = {k: float(v) if pd.notna(v) else None for k, v in r.items()}
        data["cell"] = ids.tolist()
        data["offset"] = np.r_[a, b[-1]].round(7).tolist()
        assert np.diff(data["offset"]).min() > 0
        for bed, (z, f) in records.items():
            sample = np.array([f[q][1][ids] for q in qs])
            assert np.isfinite(z[ids]).all() and np.isfinite(sample).all() and sample.min() >= 0
            values = references.loc[[(int(r.zone), int(r.section), bed, q) for q in qs]]
            np.testing.assert_allclose(
                (sample > 0) @ (b - a), values.total_width_m, atol=1e-6, rtol=0
            )
            np.testing.assert_allclose(
                sample.max(axis=1), values.max_depth_m.fillna(0), atol=1e-7, rtol=0
            )
            data[bed] = {
                "z": z[ids].round(6).tolist(),
                "h": sample.round(6).tolist(),
                "continuous": values.continuous_width_m.round(6).tolist(),
                "total": values.total_width_m.round(6).tolist(),
                "max": values.max_depth_m.fillna(0).round(6).tolist(),
                "overlap": values.jaccard_pct.round(6).tolist(),
            }
        sections.append(data)
    if complete:
        trials.to_csv(EVIDENCE / "bank_sections.csv", index=False, float_format="%.12g")
        group = trials.groupby(["zone", "surface", "q_m3_s", "series"])
        summary = group.agg(
            count=("section", "size"),
            bank_m=("bank_span_m", "median"),
            axis_m=("continuous_width_m", "median"),
            total_m=("total_width_m", "median"),
            peak_depth_median_m=("max_depth_m", "median"),
            jaccard_median_pct=("jaccard_pct", "median"),
            width_mae_m=("axis_minus_bank_m", lambda s: s.abs().mean()),
            total_mae_m=("total_minus_bank_m", lambda s: s.abs().mean()),
        ).reset_index()
        assert summary["count"].eq(12).all()
        summary.to_csv(EVIDENCE / "bank_flows.csv", index=False, float_format="%.11g")
    return {"flows": options, "profiles": sections}


if __name__ == "__main__":
    product = profiles()
    (EVIDENCE / "cross_sections.json").write_text(
        json.dumps(product, allow_nan=False, separators=(",", ":"))
    )
    print(len(product["profiles"]), "sections,", len(product["flows"]), "paired discharges")
