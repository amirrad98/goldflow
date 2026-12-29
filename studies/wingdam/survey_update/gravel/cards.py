"""Cross-check independent 1995 field cards and test their placement. See README for limits."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from shapely.ops import substring

if __package__:
    from .prepare import HERE, TEXTURE, ZONES, geometry, project
else:
    from prepare import HERE, TEXTURE, ZONES, geometry, project


def read_fiss(path):
    doc = json.loads(path.read_text())
    if doc["crs"]["properties"]["name"].split(":")[-1] != "26910":
        raise ValueError("Expected NAD83 UTM10")
    if doc["numberMatched"] != len(doc["features"]):
        raise ValueError("Incomplete FISS response")
    selected = []
    for f in doc["features"]:
        r = f["properties"]
        if r["WBODY_ID"] != 11215:
            continue
        if not (
            r["GAZETTED_NAME"] == "LIGHTNING CREEK"
            and r["UTM_ZONE"] == 10
            and r["SOURCE_REF"] == "01-MAY-96 SWIFT RIVER STREAM INVENTORY RECONNAISSANCE 1995"
        ):
            raise ValueError("Unexpected survey or location")
        np.testing.assert_allclose(
            f["geometry"]["coordinates"], [r["UTM_EASTING"], r["UTM_NORTHING"]], rtol=0, atol=0.01
        )
        selected.append(
            {
                "observation_id": r["FISH_OBSERVATION_POINT_ID"],
                "survey_id": int(r["SOURCE"].split()[-1]),
                "east_26910": r["UTM_EASTING"],
                "north_26910": r["UTM_NORTHING"],
                "species_code": r["SPECIES_CODE"],
                "observation_date": r["OBSERVATION_DATE"],
            }
        )
    return pd.DataFrame(selected).sort_values("observation_id", ignore_index=True)


def decimal_minutes(value):
    deg, minutes, digits = value.split()
    return int(deg) + float(minutes + "." + digits) / 60


def placements(cards, fiss, line):
    """Match locations by the unique combination of species at each mainstem site."""
    grouped = fiss.groupby(["east_26910", "north_26910"])
    species = grouped.species_code.apply(lambda s: " ".join(sorted(s)))
    np.testing.assert_array_equal(sorted(species), sorted(cards.species))
    rows = []
    for card in cards.itertuples():
        x, y = species.index[species == card.species][0]
        lon, lat = -decimal_minutes(card.lon_raw), decimal_minutes(card.lat_raw)
        for method, epsg, xx, yy in [
            ("card", 4326, lon, lat),
            ("fiss", 26910, x, y),
            ("card_nad27", 4267, lon, lat),
        ]:
            pt = project(epsg, xx, yy)
            station = line.project(pt)
            row = {
                "site": card.site,
                "placement": method,
                "input_epsg": epsg,
                "input_x": xx,
                "input_y": yy,
                "e_3157": pt.x,
                "n_3157": pt.y,
                "station_m": station,
                "offset_m": pt.distance(line),
                "external_endpoint": station <= 0 or station >= line.length,
            }
            for z in ZONES:
                section = substring(line, line.length * (z - 1) / 20, line.length * z / 20)
                row[f"distance_zone{z:02d}_m"] = pt.distance(section)
            rows.append(row)
    return pd.DataFrame(rows)


def median(pebble, cobble, below=0):
    """Log-uniform 2–64 and 64–256 mm. The unknown fine tail must not contain the median."""
    target = (pebble + cobble - below) / 2
    if (target <= 0).any() or (pebble <= 0).any() or (cobble <= 0).any():
        raise ValueError("Insufficient grain-size information")
    return (
        np.where(
            target <= pebble, 2 * 32 ** (target / pebble), 64 * 4 ** ((target - pebble) / cobble)
        )
        / 1000
    )


def scenario(net, aris, card, station):
    # ARIS percentages include organics. Use a common basis of all classified mineral material.
    sites = aris[["sample_id", "station_m", *TEXTURE]].copy()
    denominator = 100 - sites.organics_pct
    sites["mineral_fines"] = (sites.sand_pct + sites.silt_clay_pct) / denominator
    sites["mineral_pebble"] = sites.pebble_pct / denominator
    sites["mineral_cobble"] = sites.cobble_pct / denominator
    sites["mineral_silt_clay"] = sites.silt_clay_pct / denominator
    sites["mineral_sand"] = sites.sand_pct / denominator
    c = ["mineral_fines", "mineral_pebble", "mineral_cobble"]
    if station is not None:
        extra = {
            "sample_id": 5,
            "station_m": station,
            "mineral_fines": card.fines_below2_pct / 100,
            "mineral_pebble": card.gravel_2_64_pct / 100,
            "mineral_cobble": card.large_64_256_pct / 100,
        }
        sites = pd.concat([sites, pd.DataFrame([extra])], ignore_index=True).sort_values(
            "station_m"
        )
    s = sites.station_m.to_numpy()
    centres = net.length_m.cumsum() - net.length_m / 2
    if not np.all(np.diff(s) > 0):
        raise ValueError("Expected strictly increasing stations")
    m = pd.DataFrame({"reach": net.reach, "centre_m": centres})
    for side, shift in [("left", -1), ("right", 0)]:
        index = np.clip(np.searchsorted(s, centres) + shift, 0, len(s) - 1)
        m[side + "_site"] = sites.sample_id.to_numpy()[index]
    m["extended"] = (centres < s[0]) | (centres > s[-1])
    m["site5_weight"] = np.interp(centres, s, (sites.sample_id == 5).astype(float))
    for col in [*TEXTURE, "mineral_silt_clay", "mineral_sand", *c]:
        m[col] = np.interp(centres, s, sites[col])
    # Different field methods provide no comparable raw percentages at mixed locations.
    # Only interpolated mineral fractions have common definitions.
    np.testing.assert_array_equal(m[TEXTURE].isna().all(axis=1), m.site5_weight > 0)
    np.testing.assert_allclose(m[c].sum(axis=1), 1, rtol=0, atol=1e-12)
    for name in ["pebble", "cobble"]:
        m["coarse_" + name] = m["mineral_" + name] / (m.mineral_pebble + m.mineral_cobble)
    m["host_d50_m"] = median(m.coarse_pebble, m.coarse_cobble)
    m["mineral_m"] = median(m.mineral_pebble, m.mineral_cobble, m.mineral_fines)
    return m


def compare(net, mixtures):
    """Use physical overlaps for partial reaches at the edges of each station interval."""
    rows = []
    for z in ZONES:
        length = net.length_m.sum() / 20
        a, b = (z - 1) * length, z * length
        overlap = np.maximum(
            0, np.minimum(net.station_end_m, b) - np.maximum(net.station_start_m, a)
        )
        np.testing.assert_allclose(overlap.sum(), length)
        for label, frame in mixtures.items():
            row = {
                "zone": z,
                "mixture": label,
                "pebble_min_mm": 4 if label in ("framework", "alternate") else 2,
                "site5_weight": np.average(frame.site5_weight, weights=overlap)
                if "site5_weight" in frame
                else 0,
            }
            for col in ("host_d50_m", "mineral_m", "coarse_cobble"):
                row[col] = np.average(frame[col], weights=overlap)
            rows.append(row)
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fiss", type=Path, help="BC FISS response for the 1995 inventory")
    parser.add_argument("--output", type=Path, default=HERE)
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    net, line, _ = geometry()
    cards = pd.read_csv(HERE / "cards.csv")
    np.testing.assert_array_equal(cards.site, [1, 5, 23])
    for cols in [
        ["riffle_pct", "pool_pct", "run_pct"],
        ["fines_below2_pct", "gravel_2_64_pct", "large_64_256_pct"],
    ]:
        np.testing.assert_array_equal(cards[cols].sum(axis=1), 100)
    if not cards.bedrock_pct.isna().all():
        raise ValueError("Blank bedrock entries are unknown")
    fiss = read_fiss(args.fiss) if args.fiss else pd.read_csv(HERE / "fiss.csv")
    if args.fiss:
        fiss.to_csv(args.output / "fiss.csv", index=False)
    spatial = placements(cards, fiss, line)
    spatial.to_csv(args.output / "placements.csv", index=False, float_format="%.14g")
    print(
        spatial[
            ["site", "placement", "station_m", "offset_m", "distance_zone08_m", "distance_zone18_m"]
        ].to_string(index=False)
    )
    chosen = spatial[spatial.site == 5].set_index("placement").station_m
    if (
        spatial.loc[spatial.site != 5, "offset_m"].min() < 5000
        or not ((chosen > 0) & (chosen < line.length)).all()
    ):
        raise ValueError("Review changed coordinates")
    aris = pd.read_csv(HERE / "observations.csv")
    card = cards.set_index("site").loc[5]
    reference = pd.read_csv(HERE / "framework.csv")
    mixtures = {"framework": reference, "alternate": pd.read_csv(HERE / "alternate.csv")}
    for method, station in [
        ("baseline2", None),
        ("site5_card", chosen.card),
        ("site5_fiss", chosen.fiss),
    ]:
        m = scenario(net, aris, card, station)
        if station is not None:
            m["evidence"] = (
                "ARIS 40787 and 1995 CA964 Site 5 | "
                + method
                + " | assumed 2 mm class limit for ARIS"
            )
            m.loc[m.site5_weight == 0, "evidence"] = "ARIS 40787 | assumed 2 mm class limit"
        else:
            m["evidence"] = "ARIS 40787 | assumed 2 mm class limit"
        subset = m.site5_weight == 0
        for k in [
            "host_d50_m",
            "coarse_pebble",
            "coarse_cobble",
            "mineral_pebble",
            "mineral_cobble",
        ]:
            np.testing.assert_allclose(
                m.loc[subset, k], reference.loc[subset, k], rtol=0, atol=1e-12
            )
        m.to_csv(args.output / (method + ".csv"), index=False, float_format="%.15g")
        mixtures[method] = m
        print(
            method,
            "changed reaches",
            sum(~subset),
            "fraction at first centre",
            m.site5_weight.iloc[0],
        )
    comparison = compare(net, mixtures)
    comparison.to_csv(args.output / "sensitivity.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    main()
