"""Prepare Wingdam LiDAR, preserving modern ground elevation and raw return counts separately."""

import hashlib
import json
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import rasterio
from rasterio.merge import merge
from rasterio.transform import from_origin

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "raw"
DERIVED = ROOT / "derived"
TMP = ROOT / "tmp"
W, S, E, N = 568750, 5876900, 570340, 5879300
SHAPE = (N - S, E - W)
CRS = "EPSG:3157"
TRANSFORM = from_origin(W, N, 1, 1)
TILES = ("1_3_4", "3_1_2")


def write_grid(name, data, nodata, quantity):
    with rasterio.open(
        DERIVED / name,
        "w",
        driver="GTiff",
        width=E - W,
        height=N - S,
        count=1,
        crs=CRS,
        transform=TRANSFORM,
        dtype=data.dtype,
        nodata=nodata,
        compress="deflate",
    ) as out:
        out.write(data, 1)
        out.update_tags(
            source="LidarBC OP24BMRS001",
            date="2024-06-08",
            description=quantity,
            vertical_datum="CGVD2013",
        )


def mosaic():
    files = [next(RAW.glob(f"bc_093h001_{tile}_*.tif")) for tile in ("1_3_2", *TILES)]
    with ExitStack() as stack:
        datasets = [stack.enter_context(rasterio.open(f)) for f in files]
        for ds in datasets:
            assert ds.crs.to_epsg() == 6653 and ds.res == (1.0, 1.0)
        a, t = merge(datasets, bounds=(W, S, E, N), nodata=-32767.0, method="first")
        assert t == TRANSFORM and a.shape[1:] == SHAPE
    z = a[0]
    print("Terrain void cells", int((z == -32767).sum()))
    write_grid("elevation.tif", z, -32767.0, "Ground elevation in m, water surfaces uncertain")
    return z


def counts(tile):
    import laspy

    source = RAW / f"{tile}.laz"
    total = np.zeros(SHAPE, np.uint32)
    ground = np.zeros_like(total)
    # One return (not one emitted pulse) per record. Use standard unclassified and ground classes only.
    with laspy.open(source) as las:
        n = 0
        assert las.header.parse_crs().sub_crs_list[0].to_epsg() == 3157
        for chunk in las.chunk_iterator(500000):
            x = np.floor(chunk.x).astype("i4") - W
            y = N - 1 - np.floor(chunk.y).astype("i4")
            c = np.asarray(chunk.classification)
            keep = (x >= 0) & (x < E - W) & (y >= 0) & (y < N - S) & ((c == 1) | (c == 2))
            np.add.at(total, (y[keep], x[keep]), 1)
            keep &= c == 2
            np.add.at(ground, (y[keep], x[keep]), 1)
            n += len(chunk)
        assert n == las.header.point_count
    with source.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    meta = {
        "tile": tile,
        "points": n,
        "sha256": sha,
        "bytes": source.stat().st_size,
        "retained_class_1_2": int(total.sum()),
        "retained_class_2": int(ground.sum()),
    }
    print(meta, flush=True)
    for a in (total, ground):
        assert a.max() < 65535
    np.savez_compressed(
        TMP / f"{tile}.npz", total=total.astype("uint16"), ground=ground.astype("uint16")
    )
    (DERIVED / f"laz_{tile}.json").write_text(json.dumps(meta, indent=2) + "\n")


def consolidate():
    import shapely
    from pyproj import Transformer
    from rasterio.features import geometry_mask
    from shapely import transform
    from shapely.geometry import shape

    reproject = Transformer.from_crs(26910, CRS, always_xy=True)
    tiles = json.loads((RAW / "lidar4.geojson").read_text())["features"]
    footprint = shapely.union_all(
        [
            shape(i["geometry"])
            for i in tiles
            if i["properties"]["maptile"] in ["093h001_" + t for t in TILES]
        ]
    )
    footprint = transform(footprint, reproject.transform, interleaved=False)
    outside = geometry_mask([footprint], SHAPE, TRANSFORM)
    for key in ("total", "ground"):
        arr = sum(np.load(TMP / f"{t}.npz")[key].astype("int32") for t in TILES)
        assert arr.max() < 65535
        arr[outside] = 65535
        write_grid(
            f"{key}_returns.tif",
            arr.astype("uint16"),
            65535,
            f"{key} laser returns per 1 m cell, 65535 outside point tile footprints",
        )


if __name__ == "__main__":
    import sys

    TMP.mkdir(exist_ok=True)
    DERIVED.mkdir(exist_ok=True)
    if len(sys.argv) > 1:
        if sys.argv[1] not in TILES:
            raise SystemExit("Unknown point tile")
        counts(sys.argv[1])
    else:
        mosaic()
        if all((TMP / f"{t}.npz").exists() for t in TILES):
            consolidate()
