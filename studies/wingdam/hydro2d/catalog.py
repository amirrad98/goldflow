"""Build solver snapshots for exact gauge discharges. Resumable by case and discharge."""

import argparse
import hashlib
from pathlib import Path

import numpy as np

if __package__:
    from .mesh import ROOT, build
    from .run import run
else:
    from mesh import ROOT, build
    from run import run
from goldflow.cycles import load_experiment


def key(q):
    return f"Q{round(q * 100):04d}"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--area", type=float, default=8)
    p.add_argument("--q", nargs="+", type=float)
    p.add_argument("--threads", type=int, default=5)
    p.add_argument("--year", type=int, choices=(1938, 1939), default=1939)
    p.add_argument("--cut", type=float, choices=(0, 0.3), default=0)
    p.add_argument("--width", type=float, default=85)
    p.add_argument("--folder", type=Path, default=ROOT / "tmp/hydraulic")
    args = p.parse_args()
    exp = load_experiment(ROOT / ("control1938.yaml" if args.year == 1938 else "cycles.yaml"))
    folder = args.folder / f"a{args.area:g}w{args.width:g}c{round(args.cut * 100)}"
    folder.mkdir(exist_ok=True, parents=True)
    meshfile = folder / "mesh.npz"
    if not meshfile.exists():
        np.savez_compressed(meshfile, **build(args.area, args.width))
    mesh = dict(np.load(meshfile))
    digest = hashlib.sha256(mesh["cells"].tobytes() + mesh["xy"].tobytes()).hexdigest()
    observed = set(exp.days.q_m3_s)
    first = [7.99, 11, 49.3, 21.3, 22.4, 15.9, 34.5, 12.1, 13.1, 27.4, 44.7]
    if args.year == 1938:
        first = [6.80, 7.02, 22.5, 4.73]
    order = args.q or first + sorted(observed - set(first))
    if set(order) - observed:
        raise ValueError("Use discharges from the study hydrograph")
    for q in order:
        path = folder / key(q)
        if path.with_suffix(".npz").exists() and path.with_suffix(".csv").exists():
            with np.load(path.with_suffix(".npz")) as state:
                if state["mesh"] != digest or state["q"] != q or state["cut"] != args.cut:
                    raise ValueError("Cached snapshot mismatch")
            continue
        print(f"Starting {path.name} | {len(mesh['cells'])} cells", flush=True)
        run(mesh, exp, float(q), args.cut, "DE1", args.threads, 7200, 120, path, check=True)


if __name__ == "__main__":
    main()
