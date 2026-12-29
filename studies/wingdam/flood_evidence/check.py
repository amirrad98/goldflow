"""Offline audit of high flows at 08KE004. Use --refresh only to recheck API availability."""

import argparse
import json
from pathlib import Path

import pandas as pd
import requests
from scipy.signal import find_peaks

HERE = Path(__file__).resolve().parent
STATION = "08KE004"


def verify() -> pd.DataFrame:
    raw = json.loads((HERE.parent / "raw/08KE004.geojson").read_text())
    data = pd.DataFrame(
        [
            {
                "station": row["STATION_NUMBER"],
                "date": row["DATE"],
                "q_m3_s": round(row["DISCHARGE"], 3),
                "flag": row["DISCHARGE_SYMBOL_EN"] or "",
            }
            for feature in raw["features"]
            if (row := feature["properties"])["LEVEL"] is None
        ]
    ).sort_values("date", ignore_index=True)
    prepared = pd.read_csv(HERE.parent / "derived/daily.csv", keep_default_na=False)
    pd.testing.assert_frame_equal(data, prepared, check_exact=True)
    assert len(data) == len(raw["features"]) == data.date.nunique() == 337
    assert set(data.station) == {STATION} and data.flag.eq("Estimated").sum() == 35
    data["date"] = pd.to_datetime(data.date)
    return data


def identify(data: pd.DataFrame) -> None:
    median, p90 = data.q_m3_s.quantile([0.5, 0.9])
    days = pd.Timedelta(days=1)
    crests = []
    windows = []
    for _, season in data.groupby(data.date.diff().ne(days).cumsum()):
        peaks, props = find_peaks(season.q_m3_s, height=p90, prominence=median)
        for i, peak in enumerate(peaks):
            row = season.iloc[peak]
            crests.append(
                {
                    "date": row.date,
                    "q_m3_s": row.q_m3_s,
                    "prominence_m3_s": round(props["prominences"][i], 3),
                    "agency_flag": row.flag,
                }
            )
        high = season[season.q_m3_s > p90]
        for _, event in high.groupby(high.date.diff().ne(days).cumsum()):
            peak = event.loc[event.q_m3_s.idxmax()]
            windows.append(
                {
                    "first_day": event.date.iloc[0],
                    "last_day": event.date.iloc[-1],
                    "n_days": len(event),
                    "estimated_days": event.flag.eq("Estimated").sum(),
                    "peak_date": peak.date,
                    "peak_daily_m3_s": peak.q_m3_s,
                    "volume_m3": round(event.q_m3_s.sum() * 86400),
                }
            )
    assert len(windows) == 3 and len(crests) == 4
    pd.DataFrame(crests).to_csv(HERE / "crests.csv", index=False)
    pd.DataFrame(windows).to_csv(HERE / "exceedances.csv", index=False)
    replay = data[data.date.between("1939-04-27", "1939-05-31")]
    assert len(replay) == 35 and replay.flag.eq("Estimated").sum() == 6
    assert replay.date.diff().dropna().eq(days).all()
    assert round(replay.q_m3_s.sum() * 86400) == 61_628_256


def availability() -> None:
    results = []
    for collection in ("stations", "annual-peaks", "annual-statistics", "realtime"):
        query = (
            "bbox=-122.01,53.01,-121.90,53.09"
            if collection == "stations"
            else f"STATION_NUMBER={STATION}"
        )
        url = f"https://api.weather.gc.ca/collections/hydrometric-{collection}/items?{query}&limit=100&f=json"
        response = requests.get(url, timeout=30)
        response.raise_for_status()
        body = response.json()
        results.append(
            {
                "query": url,
                "response_utc": body["timeStamp"],
                "matched": body["numberMatched"],
                "station_numbers": sorted(
                    {f["properties"]["STATION_NUMBER"] for f in body["features"]}
                ),
            }
        )
    (HERE / "availability.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refresh", action="store_true")
    options = parser.parse_args()
    identify(verify())
    if options.refresh:
        availability()
