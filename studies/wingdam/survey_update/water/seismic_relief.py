"""Compare vertical relief across the 2015 map edges, with no datum tie or fit.

Needs the optional relief mesh. Signed sag is height of the chord between the
mapped edges or the two outer receivers minus height at each comparison point.
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
import shapely
from scipy.integrate import trapezoid
from scipy.ndimage import map_coordinates

HERE = Path(__file__).resolve().parent
STUDY = HERE.parents[1]


def series(df, offsets):
    a = df.sl15_5_m_nne.values
    x = np.interp(offsets, a, df.east_m)
    y = np.interp(offsets, a, df.north_m)
    return x, y


def sag(s, height):
    chord = np.interp(s, [s[0], s[-1]], [height[0], height[-1]])
    return chord - height


def build(n=1601):
    df = pd.read_csv(HERE / "seismic_crossing.csv")
    phones = df[df.feature.str.startswith("geophone")]
    edges = df[df.feature.str.startswith("mapped edge")].sl15_5_m_nne
    assert list(phones.feature) == [f"geophone {k}" for k in range(18, 22)]
    span = np.linspace(*edges, n)
    s = np.r_[span, phones.sl15_5_m_nne]
    traces = {
        "2015 drawn": np.interp(s, df.sl15_5_m_nne, df.drawn_surface_m),
        "2015 receiver interpolation": np.interp(s, phones.sl15_5_m_nne, phones.drawn_surface_m),
    }
    x, y = series(df, s)
    with rasterio.open(STUDY / "derived/elevation.tif") as dem:
        assert dem.crs.to_epsg() == 3157 and dem.res == (1, 1)
        raster = dem.read(1, masked=True).filled(np.nan).astype(float)
        inverse = ~dem.transform
    path = STUDY / "tmp/survey_flow/relief/mesh.npz"
    if not path.is_file():
        path = STUDY.parents[1] / "outputs/wingdam_surveys/flow/relief_cells.npz"
    with np.load(path) as mesh:
        if "crs" in mesh and str(mesh["crs"]) != "EPSG:3157":
            raise ValueError("Unexpected relief mesh coordinates")
        tri = (mesh["xy"] + mesh["origin"])[mesh["cells"]]
        idx = shapely.STRtree(shapely.polygons(tri))
        np.testing.assert_allclose(mesh["z_area"] - mesh["relief_m"], mesh["z"], atol=1e-8, rtol=0)
        base, relief = mesh["z_area"], mesh["z"]
    rows = []
    for east, north in [(0, 0), (-1, 0), (1, 0), (0, -1), (0, 1), (-2, 0), (2, 0), (0, -2), (0, 2)]:
        c, r = inverse * (x + east, y + north)
        cells, ix = idx.query(shapely.points(x + east, y + north), predicate="within")
        assert len(cells) == len(s) and np.array_equal(np.sort(cells), np.arange(len(s)))
        ix = ix[np.argsort(cells)]
        cases = {
            "DTM bilinear": map_coordinates(raster, [r - 0.5, c - 0.5], order=1),
            "mesh area": base[ix],
            "mesh relief": relief[ix],
        }
        if east == north == 0:
            cases.update(traces)
        for name, values in cases.items():
            assert np.isfinite(values).all()
            rate = sag(span, values[:n])
            broad = sag(s[n:], values[n:])

            def residual(key, rate=rate):
                return np.sqrt(np.mean((rate - sag(span, traces[key][:n])) ** 2))

            rows.append(
                {
                    "profile": name,
                    "shift_east_m": east,
                    "shift_north_m": north,
                    "receiver19_below_outer_chord_m": broad[1],
                    "receiver20_below_outer_chord_m": broad[2],
                    "mean_below_edge_chord_m": trapezoid(rate, span) / np.ptp(span),
                    "max_below_edge_chord_m": rate.max(),
                    "rms_edge_chord_to_drawn_m": residual("2015 drawn"),
                    "rms_edge_chord_to_receivers_m": residual("2015 receiver interpolation"),
                }
            )
    return pd.DataFrame(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    table = build()
    np.testing.assert_allclose(
        table.select_dtypes("number"), build(12801).select_dtypes("number"), atol=0.001, rtol=0
    )
    target = HERE / "seismic_relief.csv"
    csv = table.to_csv(index=False, float_format="%.5f", lineterminator="\n")
    if args.write:
        target.write_text(csv)
    elif target.read_text() != csv:
        raise ValueError("Profile check has changed")
    print(target.name, len(table))
