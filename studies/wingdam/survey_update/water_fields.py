"""Compare cell-averaged terrain with the original centre samples at the same flows."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import rasterio

from goldflow.cycles import load_experiment
from goldflow.mesh_cycles import read_cells
from goldflow.terrain.footprint import triangle_means

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
OUT = STUDY.parents[1] / "outputs/wingdam_surveys"
PRIOR = OUT.parent / "wingdam_cycles"
CACHE = STUDY / "tmp/survey_flow"
sys.path.insert(0, str(STUDY))
from hydro2d.catalog import key
from hydro2d.coupling import collect
from hydro2d.run import run


def construct():
    """Keep the cells and boundaries fixed while changing terrain sampling alone."""
    manifest = json.loads((STUDY / "sources.json").read_text())
    hashes = {row["file"]: row["sha256"] for row in manifest["derived"]}
    grids = []
    transform = None
    for name in ("elevation.tif", "ground_returns.tif", "total_returns.tif"):
        path = STUDY / "derived" / name
        if hashlib.sha256(path.read_bytes()).hexdigest() != hashes[name]:
            raise ValueError(f"Unexpected study input {name}")
        with rasterio.open(path) as f:
            if f.crs.to_epsg() != 3157 or f.res != (1, 1) or (grids and transform != f.transform):
                raise ValueError("Check grid alignment and units")
            transform = f.transform
            grids.append(f.read(1, masked=True))
    dem, ground, combined = grids
    if np.ma.any(combined < ground) or not np.array_equal(ground.mask, combined.mask):
        raise ValueError("Mismatched LiDAR counts")
    base = PRIOR / "flow/cells.npz"
    read_cells(load_experiment(STUDY / "cycles.yaml"), base)
    keep = "xy cells origin z r s lateral feed edge_i edge_j zref unit outlet_z length area_bound half_width"
    with np.load(base) as f:
        mesh = {k: f[k] for k in keep.split()}
        original_area = f["areas"]
    triangles = mesh["xy"][mesh["cells"]] + mesh["origin"]
    z, c2, c12, known = triangle_means(
        triangles,
        transform,
        [
            dem,
            (ground > 0).filled(False),
            (combined > 0).filled(False),
            ~np.ma.getmaskarray(ground),
        ],
    ).T
    for c in (c2, c12, known):
        np.clip(c, 0, 1, out=c)
    if (c12 < c2 - 1e-9).any() or (known < c12 - 1e-9).any():
        raise ValueError("Invalid return fractions")
    # Preserve the earlier cell-centre sampling for paired comparisons only.
    mesh["z_point"] = mesh["z"]
    mesh["z"] = z
    mesh["ground_area_fraction"] = c2
    mesh["any_area_fraction"] = c12
    mesh["tile_area_fraction"] = known
    change = z - mesh["z_point"]
    print(
        "Cells",
        len(z),
        "area m²",
        original_area.sum(),
        "z change m",
        np.percentile(change, [0, 1, 50, 99, 100]),
    )
    print("Uncovered m²", np.dot(original_area, 1 - known))
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / "mesh.npz"
    if path.exists():
        with np.load(path) as previous:
            for k, v in mesh.items():
                np.testing.assert_allclose(v, previous[k], rtol=0, atol=1e-8)
        return
    np.savez_compressed(path, **mesh)


def solve(threads, part, parts, year, relief=False):
    cache = CACHE / "relief" if relief else CACHE
    exp = load_experiment(STUDY / ("cycles.yaml" if year == 1939 else "control1938.yaml"))
    with np.load(cache / "mesh.npz") as f:
        mesh = dict(f)
    if parts < 1 or not 0 <= part < parts or threads < 1:
        raise ValueError("Invalid worker partition")
    digest = hashlib.sha256(mesh["cells"].tobytes() + mesh["xy"].tobytes()).hexdigest()
    order = sorted(exp.days.q_m3_s.unique(), reverse=True)
    for q in order[part::parts]:
        path = cache / key(q)
        if path.with_suffix(".npz").exists() and path.with_suffix(".csv").exists():
            with np.load(path.with_suffix(".npz")) as data:
                if data["mesh"] != digest or data["q"] != q or data["cut"] != 0:
                    raise ValueError("Wrong cached run")
                np.testing.assert_allclose(data["z"], mesh["z"], atol=1e-10, rtol=0)
            continue
        print("Starting", path.name, flush=True)
        run(mesh, exp, float(q), 0, "DE1", threads, 7200, 120, path, check=True)


def export(year, relief=False):
    cache = CACHE / "relief" if relief else CACHE
    exp = load_experiment(STUDY / ("cycles.yaml" if year == 1939 else "control1938.yaml"))
    tag = "main" if year == 1939 else "control1938"
    if relief:
        tag = "relief"
    folder = OUT / "flow"
    with np.load(cache / "mesh.npz") as mesh:
        for q in set(exp.days.q_m3_s):
            with np.load(cache / (key(q) + ".npz")) as d:
                np.testing.assert_allclose(d["z"], mesh["z"], rtol=0, atol=1e-10)
    table, audit = collect(cache, exp, exp.days.q_m3_s, folder, tag)
    table.to_csv(
        folder / ("fields.csv" if tag == "main" else tag + ".csv"),
        index=False,
        float_format="%.12g",
        lineterminator="\n",
    )
    print(
        year,
        len(audit),
        "solutions, max outlet error %",
        audit.max_q_error_pct.max(),
        "max water residual m³",
        audit.peak_abs_error_m3.max(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("prepare", "solve", "export"))
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--part", type=int, default=0)
    parser.add_argument("--parts", type=int, default=1)
    parser.add_argument("--year", type=int, choices=(1939, 1938), default=1939)
    parser.add_argument(
        "--relief", action="store_true", help="Use the test incision prepared by relief.py"
    )
    a = parser.parse_args()
    if a.relief and (a.year != 1939 or a.command == "prepare"):
        parser.error("Run relief.py to prepare the separate 1939 sensitivity")
    if a.command == "prepare":
        construct()
    elif a.command == "solve":
        solve(a.threads, a.part, a.parts, a.year, a.relief)
    elif a.command == "export":
        export(a.year, a.relief)
