"""Offline site export. Only the simulated tables are test fixtures."""

from importlib import import_module
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from shapely import LineString


def test_flood_geopackage(tmp_path, monkeypatch):
    pytest.importorskip("geopandas")
    io = pytest.importorskip("pyogrio")
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]))
    gis = import_module("studies.wingdam.scripts.flood_gis")
    net = pd.read_csv(gis.STUDY / "derived/network.csv")
    route = LineString([*zip(net.x0, net.y0, strict=True), (net.x1.iloc[-1], net.y1.iloc[-1])])
    cuts = np.linspace(0, route.length, 21)
    zones = pd.DataFrame({"zone": np.arange(1, 21), "from_m": cuts[:-1], "to_m": cuts[1:]})
    zones.iloc[::-1].to_csv(tmp_path / "zones.csv", index=False)
    net[["reach", "slope"]].iloc[::-1].to_csv(tmp_path / "by_reach.csv", index=False)
    target = gis.write(tmp_path)
    written = io.read_dataframe(target, layer="zones")
    assert written.crs.to_epsg() == 3157
    np.testing.assert_allclose(written.length, np.diff(cuts))
    for part in written.itertuples():
        np.testing.assert_allclose(
            part.geometry.coords[0], route.interpolate(part.from_m).coords[0], rtol=0, atol=1e-6
        )
    np.testing.assert_allclose(io.read_dataframe(target, layer="by_reach").slope, net.slope)
    sites = io.read_dataframe(target, layer="channel_samples")
    assert len(sites) == 6
    np.testing.assert_allclose(sites.distance(route), sites.distance_to_line_m, atol=1e-6)
    gauge = io.read_dataframe(target, layer="gauge")
    assert gauge.station.tolist() == ["08KE004"]
    assert gauge.distance(route).iloc[0] == pytest.approx(79.2, abs=0.1)
    lines = tmp_path / "zones.geojson"
    geographic = io.read_dataframe(lines)
    assert geographic.crs.to_epsg() == 4326
    assert geographic.to_crs(3157).geom_equals_exact(written, 0.05).all()
    assert "cell_mean_d105" not in geographic
    centres = written.geometry.interpolate(0.5, normalized=True).to_crs(4326)
    np.testing.assert_allclose(geographic.lon_mid, centres.x, rtol=0, atol=5e-7)
    np.testing.assert_allclose(geographic.lat_mid, centres.y, rtol=0, atol=5e-7)

    # Shuffled input tests common zone IDs across days and routing methods.
    cases = ["anuga", "paths", "paths_linear"]
    scores = pd.MultiIndex.from_product(
        [cases, [35, 105], zones.zone], names=["scenario", "day", "zone"]
    ).to_frame(index=False)
    scores["seeds"] = 16
    scores["mean_n"] = np.arange(len(scores), dtype=float)
    scores["pooled_survival"] = scores.mean_n / len(scores)
    scores.iloc[::-1].to_csv(tmp_path / "stability.csv", index=False)
    gis.write(tmp_path)
    scored = io.read_dataframe(lines)
    np.testing.assert_array_equal(scored.zone, zones.zone)
    for case, label in zip(cases, ["reach", "cell", "linear"], strict=True):
        for day in (35, 105):
            rows = scores[(scores.scenario == case) & (scores.day == day)]
            np.testing.assert_allclose(scored[f"{label}_mean_d{day}"], rows.mean_n)
            np.testing.assert_allclose(scored[f"{label}_fraction_d{day}"], rows.pooled_survival)
    valid_lines = lines.read_bytes()
    valid = target.read_bytes()
    scores.iloc[:-1].to_csv(tmp_path / "stability.csv", index=False)
    with pytest.raises(ValueError, match="all study zones"):
        gis.write(tmp_path)
    assert target.read_bytes() == valid
    assert lines.read_bytes() == valid_lines
    zones.loc[1, "from_m"] += 0.05
    zones.to_csv(tmp_path / "zones.csv", index=False)
    with pytest.raises(ValueError, match="partition"):
        gis.write(tmp_path)
    assert target.read_bytes() == valid
    assert lines.read_bytes() == valid_lines
