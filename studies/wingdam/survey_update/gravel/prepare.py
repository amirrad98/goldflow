"""Create coarse and mineral mixtures from six ARIS stream sites. All units are SI except percentages."""

import argparse
import hashlib
import io
import json
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import shapely
from shapely.ops import substring

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[1]
sys.path.insert(0, str(STUDY))
from bed_evidence.channel_samples import STREAM, extract, geometry, project
from scripts.bed_profile import medians

TEXTURE = ["cobble_pct", "pebble_pct", "sand_pct", "silt_clay_pct", "organics_pct"]
SHAPES = {
    "Rounded (%)": "rounded_pct",
    "Sub-Angular (%)": "subangular_pct",
    "Angular (%)": "angular_pct",
    "Platy/Flat (%)": "platy_flat_pct",
}
WORKBOOK_HASH = "0ac539505afdc61e6821e25a0e5804b4e16ad6301509e8267ff34ad1d70f13a2"
ZONES = (8, 18)


def extract_descriptions():
    """Verify the published archive, join by ID, then verify the original worksheet row."""
    manifest = json.loads((STUDY / "sources.json").read_text())
    source = next(s for s in manifest["sources"] if s["file"] == "aris40787Z.zip")
    path = STUDY / "raw" / source["file"]
    if hashlib.sha256(path.read_bytes()).hexdigest() != source["sha256"]:
        raise ValueError("The ARIS archive has changed")
    with zipfile.ZipFile(path) as archive:
        content = archive.read(STREAM)
    if hashlib.sha256(content).hexdigest() != WORKBOOK_HASH:
        raise ValueError("The 2021 stream workbook has changed")
    shape = pd.read_excel(
        io.BytesIO(content),
        sheet_name="survey_0",
        usecols=["Sample Number", *SHAPES],
    )
    shape["row_check"] = shape.index + 2
    sites = extract().merge(
        shape.rename(columns={"Sample Number": "sample_id", **SHAPES}),
        on="sample_id",
        validate="1:1",
        how="left",
    )
    np.testing.assert_array_equal(sites.excel_row, sites.pop("row_check"))
    return sites


def check_sites(sites, line, width):
    original = pd.read_csv(STUDY / "bed_evidence/channel_samples.csv")
    pd.testing.assert_frame_equal(
        sites[original.columns].astype({"date_time": str, "fwa_id": str, "stream_width_raw": str}),
        original.astype({"date_time": str, "fwa_id": str, "stream_width_raw": str}),
        check_dtype=False,
        rtol=1e-12,
        atol=1e-8,
    )
    if not (
        len(sites) == 6
        and sites.sample_id.is_unique
        and sites.contamination.eq("Possible").all()
        and sites.stream_class.eq("Primary").all()
        and sites.bedrock_exposed.eq("No").all()
    ):
        raise ValueError("Recheck source and selection")
    np.testing.assert_allclose(sites[TEXTURE].to_numpy().sum(axis=1), 100)
    np.testing.assert_array_equal(sites.loc[sites.angular_pct.isna(), "sample_id"], [59504, 59506])
    np.testing.assert_allclose(sites[list(SHAPES.values())].sum(axis=1), 100)
    for crs, x, y, prefix in [
        (26910, sites.east_raw, sites.north_raw, ""),
        (4326, sites.longitude_raw, sites.latitude_raw, "alternate_"),
    ]:
        pts = project(crs, x, y)
        np.testing.assert_allclose(
            shapely.line_locate_point(line, pts), sites[prefix + "station_m"], atol=1e-6, rtol=0
        )
        np.testing.assert_array_equal(
            shapely.intersects(pts, width), sites[prefix + "inside_width"]
        )
    np.testing.assert_array_equal(sites.loc[~sites.alternate_inside_width, "sample_id"], [59506])


def mixture(centres, sites):
    """Linearly interpolate the five reported percentages, then condition on selected classes."""
    x = np.asarray(centres, dtype=float)
    station = sites.station_m.to_numpy()
    if not np.all(np.diff(station) > 0):
        raise ValueError("Need strictly increasing stations")
    m = pd.DataFrame({k: np.interp(x, station, sites[k]) for k in TEXTURE})
    m["centre_m"] = x
    r = np.clip(np.searchsorted(station, x), 0, len(station) - 1)
    l = np.clip(np.searchsorted(station, x, side="right") - 1, 0, len(station) - 1)
    m["left_site"] = sites.sample_id.to_numpy()[l]
    m["right_site"] = sites.sample_id.to_numpy()[r]
    m["extended"] = (x < station[0]) | (x > station[-1])
    for label, names in [
        ("coarse", ["pebble", "cobble"]),
        ("mineral", ["silt_clay", "sand", "pebble", "cobble"]),
    ]:
        bins = [name + "_pct" for name in names]
        weights = m[bins].to_numpy()
        if (
            not np.isfinite(weights).all()
            or (weights < 0).any()
            or (weights.sum(axis=1) <= 0).any()
        ):
            raise ValueError("Invalid size fractions")
        fractions = weights / weights.sum(axis=1)[:, None]
        np.testing.assert_allclose(fractions.sum(axis=1), 1.0, atol=1e-12, rtol=0)
        for name, values in zip(names, fractions.T, strict=True):
            m[label + "_" + name] = values
    m["host_d50_m"], m["mineral_m"] = medians(m)
    return m[
        [
            "centre_m",
            "left_site",
            "right_site",
            "extended",
            *TEXTURE,
            "coarse_pebble",
            "coarse_cobble",
            "mineral_silt_clay",
            "mineral_sand",
            "mineral_pebble",
            "mineral_cobble",
            "host_d50_m",
            "mineral_m",
        ]
    ]


def profile(net, sites, choice):
    """Test class and median reconstruction at source locations before gridding."""
    at_site = mixture(sites.station_m, sites)
    np.testing.assert_allclose(at_site[TEXTURE], sites[TEXTURE])
    coarse, mineral = medians(sites)
    np.testing.assert_allclose(at_site.host_d50_m, coarse)
    np.testing.assert_allclose(at_site.mineral_m, mineral)
    np.testing.assert_array_equal(at_site.left_site, sites.sample_id)
    np.testing.assert_array_equal(at_site.right_site, sites.sample_id)
    m = mixture(net.length_m.cumsum() - net.length_m / 2, sites)
    m.insert(0, "reach", net.reach.to_numpy())
    m["evidence"] = "ARIS 40787 | " + choice + " | class interpolation and inferred medians"
    return m


def proximity(sites, line, choice):
    """Compare longitudinal and straight-line separations on the supplied route."""
    if choice == "UTM":
        points = project(26910, sites.east_raw, sites.north_raw)
    else:
        points = project(4326, sites.longitude_raw, sites.latitude_raw)
    rows = []
    for zone in ZONES:
        a, b = (zone - 1) * line.length / 20, zone * line.length / 20
        segment = substring(line, a, b)
        for point, obs in zip(points, sites.itertuples(), strict=True):
            s = line.project(point)
            rows.append(
                {
                    "zone": zone,
                    "from_m": a,
                    "to_m": b,
                    "coordinate_choice": choice,
                    "sample_id": obs.sample_id,
                    "station_m": s,
                    "projected_zone": int(s * 20 / line.length) + 1,
                    "station_to_midpoint_m": s - (a + b) / 2,
                    "along_to_zone_m": max(a - s, s - b, 0.0),
                    "point_to_segment_m": segment.distance(point),
                    "inside_width": obs.inside_width
                    if choice == "UTM"
                    else obs.alternate_inside_width,
                }
            )
    return pd.DataFrame(rows)


def compare(net, frame, ref, choice):
    rows = []
    np.testing.assert_array_equal(frame.reach, ref.reach)
    np.testing.assert_allclose(frame.centre_m, ref.centre_m)
    for zone in ZONES:
        length = net.length_m.sum() / 20
        a, b = (zone - 1) * length, zone * length
        weights = np.maximum(
            0, np.minimum(net.station_end_m, b) - np.maximum(net.station_start_m, a)
        )
        np.testing.assert_allclose(weights.sum(), length)
        row = {"zone": zone, "coordinate_choice": choice, "from_m": a, "to_m": b}
        for col in [
            "coarse_pebble",
            "coarse_cobble",
            "mineral_pebble",
            "mineral_cobble",
            "mineral_silt_clay",
            "mineral_sand",
            "host_d50_m",
            "mineral_m",
        ]:
            row[col] = np.average(frame[col], weights=weights)
        for col in ["host_d50_m", "mineral_m"]:
            row["prior_" + col] = np.average(ref[col], weights=weights)
        rows.append(row)
    return pd.DataFrame(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--read-workbook",
        action="store_true",
        help="Rebuild observations from ARIS 40787 using openpyxl and the raw archive",
    )
    p.add_argument("--output", type=Path, default=HERE)
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    net, line, width = geometry()
    sites = extract_descriptions() if args.read_workbook else pd.read_csv(HERE / "observations.csv")
    check_sites(sites, line, width)
    if args.read_workbook:
        sites.to_csv(args.output / "observations.csv", index=False)
    prior = pd.read_csv(STUDY / "bed_profiles.csv")
    distances, checks = [], []
    for choice, file in [("UTM", "framework.csv"), ("WGS84", "alternate.csv")]:
        used = sites.copy()
        if choice == "WGS84":
            used = used[used.alternate_inside_width].copy()
            used["station_m"] = used.alternate_station_m
        frame = profile(net, used, choice)
        frame.to_csv(args.output / file, index=False, float_format="%.15g")
        distances.append(proximity(sites, line, choice))
        checks.append(compare(net, frame, prior, choice))
    pd.concat(distances).to_csv(args.output / "proximity.csv", index=False, float_format="%.12g")
    diffs = pd.concat(checks)
    diffs.to_csv(args.output / "comparison.csv", index=False, float_format="%.12g")
    print(diffs.to_string(index=False))


if __name__ == "__main__":
    main()
