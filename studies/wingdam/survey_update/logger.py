"""A separate calendar-aligned temperature proxy using BC station LIG001."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from pyproj import Transformer
from shapely.geometry import Point
from terrain.catalog import HERE as TERRAIN
from terrain.catalog import STUDY, route_and_zones

HERE = TERRAIN.parent
FOLDER = HERE / "temperature"
RAW = STUDY / "tmp/new_water/LIG001_raw.csv"
SHA = "0267828d6e2f7edcf3ba795deab7f9641db2442318350472243ff58490e11019"
URL = "https://bcmoe-prod.aquaticinformatics.net/Data/Location/Summary/Location/LIG001/Interval/Latest"


def daily(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA:
        raise ValueError("Expected the reviewed export of TW.Logger@LIG001")
    head = path.read_text().splitlines()
    assert "TW.Logger@LIG001" in head[0] and head[2].endswith("Value (°C)")
    assert "UTC-08:00" in head[2]
    data = pd.read_csv(
        path, skiprows=3, names=["when", "event", "c"], parse_dates=["when"]
    ).set_index("when")
    assert data.index.is_unique and len(data) == 8807 and data.event.isna().all()
    event = data.loc["2018-04-27":"2018-05-31"].c
    np.testing.assert_array_equal(
        event.index, pd.date_range("2018-04-27", periods=35 * 24, freq="h")
    )
    assert event.between(0, 30).all()
    table = event.resample("D").agg(hours="count", minimum_c="min", mean_c="mean", maximum_c="max")
    np.testing.assert_array_equal(table.hours, 24)
    return table.rename_axis("observed_date").reset_index()


def build(table):
    from iapws import IAPWS95

    table["observed_date"] = pd.to_datetime(table.observed_date)
    np.testing.assert_array_equal(table.observed_date, pd.date_range("2018-04-27", periods=35))
    if not (
        table.hours.eq(24)
        & table.minimum_c.ge(0)
        & table.minimum_c.le(table.mean_c)
        & table.mean_c.le(table.maximum_c)
        & table.maximum_c.le(30)
    ).all():
        raise ValueError("Expected 24 hours and ordered daily water temperature bounds")
    q = pd.read_csv(STUDY / "derived/daily.csv", keep_default_na=False)
    q = q[q.date.between("1939-04-27", "1939-05-31")].copy()
    np.testing.assert_array_equal(table.observed_date.dt.strftime("%m-%d"), q.date.str[5:])
    entries = []
    for v in table.mean_c:
        w = IAPWS95(T=273.15 + v, P=0.1)
        assert w.phase == "Liquid"
        entries.append((w.nu, w.mu, w.rho))
    table[["nu_m2_s", "mu_Pa_s", "rho_kg_m3"]] = np.array(entries)
    table.insert(0, "date", q.date.to_numpy())
    table["viscosity_evidence"] = (
        "LIG001 downstream daily mean on "
        + table.observed_date.dt.strftime("%Y-%m-%d")
        + ", transferred by calendar day, IAPWS at 0.1 MPa"
    )
    return table


def record():
    route, zones = route_and_zones()
    tx = Transformer.from_crs(4326, 3157, always_xy=True)
    site = Point(*tx.transform(-122.08298, 53.01674))
    return {
        "site": "LIG001",
        "location": "Lightning Creek at Swift River FSR",
        "responsible": "BC WLRS",
        "indicator": "TW.Logger@LIG001",
        "url": URL,
        "export": "Export all Data (CSV), TW.Logger archive member",
        "sha256_unzipped": SHA,
        "retrieved_utc": "2026-12-28",
        "timezone": "UTC-08:00",
        "latitude": 53.01674,
        "longitude": -122.08298,
        "crs": "EPSG:4326",
        "altitude_m": 846,
        "distance_to_route_m": site.distance(route),
        "distance_to_zone08_m": site.distance(zones[8]),
        "distance_to_zone18_m": site.distance(zones[18]),
        "status": "Inactive. The exported values lack per-value grades.",
        "permission": "BC public viewer. Check the source terms before redistribution.",
        "use": "Sensitivity only. No contemporaneous temperature known for the replay.",
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--raw", type=Path, default=None, help="Path of the original LIG001 export, unzipped"
    )
    args = p.parse_args()
    FOLDER.mkdir(exist_ok=True)
    path = FOLDER / "daily.csv"
    if args.raw:
        table = daily(args.raw)
    else:
        table = pd.read_csv(
            path, converters=dict.fromkeys(["minimum_c", "mean_c", "maximum_c"], float)
        )
    info = record()
    (FOLDER / "station.json").write_text(json.dumps(info, indent=2) + "\n")
    table.to_csv(path, index=False)
    values = build(table)
    values.to_csv(FOLDER / "forcing.csv", index=False)
    print(info["distance_to_route_m"], values[["mean_c", "nu_m2_s"]].agg(["min", "max", "mean"]))
