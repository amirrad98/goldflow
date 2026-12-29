"""Audit the 2-D GIS export without importing or running a hydraulic solver."""

from importlib import import_module
from pathlib import Path

import numpy as np
import pytest
import rasterio
from rasterio.transform import from_origin


def test_flow_pixels(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]))
    export = import_module("studies.wingdam.scripts.flow_rasters")
    dem = tmp_path / "template.tif"
    with rasterio.open(
        dem,
        "w",
        driver="GTiff",
        crs=3157,
        width=10,
        height=2,
        count=1,
        dtype="float32",
        transform=from_origin(501000, 5800002, 1, 1),
    ) as dst:
        dst.write(np.zeros((1, 2, 10), dtype="float32"))
    # Four triangle centres separated by 2 m. Fifth pixel lies outside the mesh.
    xy = np.array([[[x, 0], [x + 2, 0], [x + 1, 2]] for x in range(0, 8, 2)])
    np.savez(
        tmp_path / "cells.npz",
        xy=xy.reshape(-1, 2),
        origin=[501000, 5800000],
        cells=np.arange(12).reshape(4, 3),
        s=[-1, 0, 1, 2],
        length=2,
        q=[49.3, 21.3],
        active=[[True, True, False, True], [False, False, True, False]],
        h=np.full((2, 4), 2.0),
        hu=np.full((2, 4), -6.0),
        hv=np.full((2, 4), 8.0),
        tau=np.arange(8).reshape(2, 4),
    )
    export.write(tmp_path, [49.3, 21.3], dem)
    for code, col, stress in [("4930", 1, 1), ("2130", 2, 6)]:
        with rasterio.open(tmp_path / f"flow_Q{code}.tif") as src:
            assert src.crs.to_epsg() == 3157 and src.transform == from_origin(501000, 5800002, 2, 2)
            assert src.units == ("m", "m/s", "m/s", "Pa", "m/s")
            assert float(src.tags()["discharge_m3_s"]) == int(code) / 100
            grid = src.read(masked=True)
            assert grid.count() == 5
            np.testing.assert_array_equal(grid.data[:, 0, col], [2, -3, 4, stress, 5])
    with pytest.raises(ValueError, match="exactly one solver result"):
        export.write(tmp_path, [22.4], dem)
