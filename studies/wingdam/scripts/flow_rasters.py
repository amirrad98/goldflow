"""Export connected ANUGA results as GeoTIFFs on the Wingdam DEM's 2 m grid.

The value at a pixel centre is the value of its containing triangle, with no
interpolation. Use cells.npz for integrals, since small triangles can be missed.
"""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import rasterio
from rasterio.features import rasterize
from shapely import polygons

STUDY = Path(__file__).resolve().parents[1]
DEFAULT = STUDY.parents[1] / "outputs/wingdam_cycles/flow"
DEM = STUDY / "derived/elevation.tif"
CRESTS = (49.3, 21.3, 22.4)
NODATA = -9999.0
BANDS = ("Water depth", "East velocity", "North velocity", "Bed shear stress magnitude", "Speed")
UNITS = ("m", "m/s", "m/s", "Pa", "m/s")


def _grid(mesh, dem):
    """Build one triangle index per pixel using the original station interval."""
    with rasterio.open(dem) as src:
        if (
            src.crs.to_epsg() != 3157
            or src.transform
            != rasterio.transform.from_origin(src.bounds.left, src.bounds.top, 1, 1)
            or src.width % 2
            or src.height % 2
        ):
            raise ValueError("Need an even-sized 1 m EPSG:3157 template")
        shape = (src.height // 2, src.width // 2)
        transform = rasterio.transform.from_origin(src.bounds.left, src.bounds.top, 2, 2)
    s = mesh["s"]
    keep = np.flatnonzero((s >= 0) & (s < float(mesh["length"])))
    vertices = mesh["xy"] + mesh["origin"]
    items = polygons(vertices[mesh["cells"][keep]])
    index = rasterize(
        zip(items, keep.tolist(), strict=True),
        out_shape=shape,
        transform=transform,
        fill=-1,
        dtype="int32",
    )
    return index, transform


def _bands(mesh, i, index):
    """Divide signed momentum components by wet depth before computing speed."""
    valid = (index >= 0) & mesh["active"][i, index]
    ids = index[valid]
    h = mesh["h"][i, ids]
    tau = mesh["tau"][i, ids]
    if not len(ids) or (h <= 0).any() or (tau < 0).any():
        raise ValueError("Missing or invalid connected flow")
    u = mesh["hu"][i, ids] / h
    v = mesh["hv"][i, ids] / h
    data = np.full((len(BANDS), *index.shape), NODATA, dtype="float32")
    data[:, valid] = np.stack([h, u, v, tau, np.hypot(u, v)])
    if not np.isfinite(data).all():
        raise ValueError("Nonfinite field values")
    return data


def write(output: Path, qs=CRESTS, dem=DEM):
    """Read output/cells.npz and stage verified 5-band GeoTIFFs next to it."""
    with np.load(output / "cells.npz") as src:
        mesh = {
            k: src[k]
            for k in ("q", "h", "hu", "hv", "tau", "active", "s", "length", "cells", "origin", "xy")
        }
    index, transform = _grid(mesh, dem)
    with TemporaryDirectory(dir=output) as tmp:
        for q in qs:
            match = np.flatnonzero(np.isclose(mesh["q"], q, rtol=0, atol=1e-6))
            if len(match) != 1:
                raise ValueError(f"Expected exactly one solver result at {q} m³/s")
            data = _bands(mesh, match[0], index)
            path = Path(tmp) / f"flow_Q{round(q * 100):04d}.tif"
            with rasterio.open(
                path,
                "w",
                driver="GTiff",
                height=index.shape[0],
                width=index.shape[1],
                transform=transform,
                crs="EPSG:3157",
                count=len(BANDS),
                dtype="float32",
                nodata=NODATA,
                compress="deflate",
                predictor=3,
                tiled=True,
            ) as dst:
                dst.descriptions = BANDS
                dst.units = UNITS
                dst.update_tags(
                    discharge_m3_s=str(q),
                    source="Simulated ANUGA steady snapshot in cells.npz",
                    sampling="Triangle at pixel centre, no interpolation. Use mesh for integrals.",
                    coverage="Feed-connected wet triangles with centroid station in [0, route length).",
                    vector_axes="Projected easting, northing. Depth-averaged velocities.",
                )
                dst.write(data)
            with rasterio.open(path) as saved:
                if not (
                    saved.crs.to_epsg() == 3157
                    and saved.transform == transform
                    and saved.nodata == NODATA
                    and saved.descriptions == BANDS
                    and saved.units == UNITS
                    and np.array_equal(saved.read(), data)
                ):
                    raise ValueError(f"GeoTIFF readback failed: {path.name}")
            print(path.name, int(np.sum(data[0] != NODATA)), "valid pixels")
        for path in Path(tmp).glob("*.tif"):
            path.replace(output / path.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output", type=Path, default=DEFAULT, help="Directory containing cells.npz"
    )
    parser.add_argument(
        "--q", type=float, nargs="+", default=CRESTS, help="Recorded discharge(s) in m³/s"
    )
    args = parser.parse_args()
    write(args.output, args.q)
