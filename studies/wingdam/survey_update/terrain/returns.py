"""Process original June 2024 near-infrared returns within 40 m of the modelled creek."""

import hashlib
import json

import laspy
import numpy as np
import pandas as pd
import rasterio
from catalog import STUDY, route_and_zones
from rasterio.features import rasterize

TMP = STUDY / "tmp/fielddata"
DATA = STUDY / "derived"


def read(tile):
    metadata = json.loads((DATA / f"laz_{tile}.json").read_text())
    path = STUDY / f"raw/{tile}.laz"
    with path.open("rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == metadata["sha256"]
    line, _ = route_and_zones()
    with rasterio.open(DATA / "elevation.tif") as ds:
        mask = rasterize([(line.buffer(40), 1)], ds.shape, transform=ds.transform).astype(bool)
        left, _bottom, _right, top = ds.bounds
        nrow, ncol = ds.shape
    chunks = []
    seen = np.zeros(256, dtype=np.int64)
    with laspy.open(path, laz_backend=laspy.LazBackend.LazrsParallel) as f:
        h = f.header
        print(tile, h.system_identifier, h.point_count, flush=True)
        if h.system_identifier != "Riegl-VQ1560II" or not np.allclose(h.scales, 0.01):
            raise ValueError("Check laser and scaling")
        for p in f.chunk_iterator(2000000):
            x = p.X * 0.01 + h.x_offset
            y = p.Y * 0.01 + h.y_offset
            # The original count grids use half-open cells [x,x+1) × [y,y+1).
            row = int(top) - 1 - np.floor(y).astype(np.int32)
            col = np.floor(x - left).astype(np.int32)
            use = (row >= 0) & (col >= 0) & (row < nrow) & (col < ncol)
            ids = np.flatnonzero(use)
            ids = ids[mask[row[ids], col[ids]]]
            if not len(ids):
                continue
            c = p.classification[ids]
            seen += np.bincount(c, minlength=256)
            ids = ids[(c == 2) | (c == 1)]
            chunks.append(
                pd.DataFrame(
                    {
                        "x": x[ids],
                        "y": y[ids],
                        "z": p.Z[ids] * 0.01 + h.z_offset,
                        "cls": p.classification[ids],
                        "single": np.asarray(p.number_of_returns)[ids] == 1,
                        "intensity": p.intensity[ids],
                        "angle": p.scan_angle[ids] * 0.006,
                        "flight": p.point_source_id[ids],
                        "GPS": p.gps_time[ids],
                        "row": row[ids],
                        "col": col[ids],
                    }
                )
            )
        assert h.point_count == metadata["points"]
    data = pd.concat(chunks, ignore_index=True)
    print(tile, len(data), {i: int(n) for i, n in enumerate(seen) if n}, flush=True)
    np.savez_compressed(
        TMP / f"returns_{tile}.npz", **{c: data[c].values for c in data}, counts=seen
    )


if __name__ == "__main__":
    TMP.mkdir(exist_ok=True, parents=True)
    for tile in ["1_3_4", "3_1_2"]:
        read(tile)
