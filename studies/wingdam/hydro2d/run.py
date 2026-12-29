"""Solve quasi-steady daily discharges using ANUGA on the projected LiDAR terrain."""

import argparse
import hashlib
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq

if __package__:
    from .mesh import ROOT, build
else:
    from mesh import ROOT, build

from goldflow.cycles import load_experiment
from goldflow.hydrology import G, solve


def outlet_stage(m, net, z, q):
    """Normal stage in parallel strips on the actual terminal mesh edges."""
    i, j = m["edge_i"], m["edge_j"]
    vertices = m["xy"][m["cells"][i]]
    k = np.arange(len(i))
    widths = np.linalg.norm(vertices[k, (j + 1) % 3] - vertices[k, (j + 2) % 3], axis=1)
    factor = np.sqrt(net.slope[-1]) / net.manning_n[-1]

    def residual(level):
        return np.sum(widths * np.maximum(0, level - z[i]) ** (5 / 3)) * factor - q

    return brentq(residual, z[i].min(), z[i].max() + 1 + q / widths.sum())


def domain_for(m, exp, q, cut, algorithm, threads):
    import anuga

    net = exp.network
    ref = solve(net, q)
    r = m["r"]
    # A separate end member lowers only low near-channel terrain, never the whole valley.
    taper = np.clip((m["zref"] + 0.35 - m["z"]) / 0.35, 0, 1)
    taper *= np.clip(2 - 2 * abs(m["lateral"]) / net.width_m[r], 0, 1)
    z = m["z"] - cut * taper - 900
    stage = m["zref"] - 900 - cut + ref.depth_m[r]
    h = np.maximum(0, stage - z)
    u = ref.velocity_m_s[r, None] * m["unit"][r]
    hm = h[:, None] * u
    domain = anuga.Domain(
        m["xy"],
        m["cells"],
        boundary={(int(i), int(j)): "out" for i, j in zip(m["edge_i"], m["edge_j"])},
    )
    domain.set_omp_num_threads(threads, verbose=False)
    domain.set_store(False)
    domain.set_flow_algorithm(algorithm)
    domain.g = G
    for name, values in (
        ("elevation", z),
        ("stage", z + h),
        ("friction", net.manning_n[r]),
        ("xmomentum", hm[:, 0]),
        ("ymomentum", hm[:, 1]),
    ):
        domain.set_quantity(name, values, location="centroids")
    level = outlet_stage(m, net, z, q)
    domain.set_boundary(
        {
            "exterior": anuga.Reflective_boundary(domain),
            "out": anuga.Transmissive_momentum_set_stage_boundary(domain, level),
        }
    )
    feed = anuga.Region(domain, indices=m["feed"])
    inlet = anuga.Inlet_operator(
        domain, feed, Q=q, velocity=list(ref.velocity_m_s[0] * m["unit"][0])
    )
    return domain, inlet


def conserved(domain):
    return np.column_stack(
        [
            domain.quantities[name].centroid_values
            for name in ("elevation", "stage", "xmomentum", "ymomentum")
        ]
    )


def run(m, exp, q, cut, alg, threads, final, yieldstep, path, *, check=False, cfl=None):
    start = time.perf_counter()
    d, _inlet = domain_for(m, exp, q, cut, alg, threads)
    if cfl is not None:
        if not 0 < cfl <= 1:
            raise ValueError("Expected CFL in (0, 1]")
        d.set_cfl(cfl)
        np.testing.assert_equal(d.get_cfl(), cfl)
    level = outlet_stage(m, exp.network, d.quantities["elevation"].centroid_values, q) + 900
    v0 = d.get_water_volume()
    last = 0
    last_t = 0
    prev = None
    records = []
    for t in d.evolve(yieldstep=yieldstep, finaltime=final):
        v = d.get_water_volume()
        internal = d.get_fractional_step_volume_integral()
        boundary = d.get_boundary_flux_integral()
        error = v - v0 - internal - boundary
        x = conserved(d)
        h = x[:, 1] - x[:, 0]
        if not np.isfinite(x).all() or h.min() < -1e-7:
            raise ValueError("Invalid shallow water solution")
        speed = np.linalg.norm(x[:, 2:], axis=1) / np.maximum(h, 0.02)
        wet = h > 0.02
        dt = t - last_t
        delta = np.nan if prev is None else np.sum(d.areas * np.abs(h - prev)) / (dt * q)
        rec = {
            "q_m3_s": q,
            "t_s": t,
            "wall_s": time.perf_counter() - start,
            "outlet_stage_m": level,
            "volume_m3": v,
            "source_m3": internal,
            "boundary_m3": boundary,
            "error_m3": error,
            "outflow_m3_s": (last - boundary) / dt if dt else np.nan,
            "l1_volume_fraction": delta,
            "wet_area_m2": d.areas[wet].sum(),
            "h_max_m": h.max(),
            "v_max_m_s": speed[wet].max(),
            "nsteps": d.number_of_steps,
            "min_dt_s": d.recorded_min_timestep,
        }
        if cfl is not None:
            rec["cfl"] = cfl
        records.append(rec)
        print(" ".join(f"{k}={val:.4g}" for k, val in rec.items()), flush=True)
        last_t = t
        last = boundary
        prev = h
        if (
            check
            and t >= 2040
            and all(
                abs(a["outflow_m3_s"] / q - 1) < 0.005 and a["l1_volume_fraction"] < 0.01
                for a in records[-3:]
            )
        ):
            break
    pd.DataFrame(records).to_csv(Path(str(path) + ".csv"), index=False)
    fingerprint = hashlib.sha256(m["cells"].tobytes() + m["xy"].tobytes()).hexdigest()
    np.savez_compressed(
        Path(str(path) + ".npz"),
        q=q,
        z=x[:, 0] + 900,
        h=h,
        hu=x[:, 2],
        hv=x[:, 3],
        areas=d.areas,
        cut=cut,
        alg=alg,
        mesh=fingerprint,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--area", type=float, default=16)
    p.add_argument("--q", type=float, default=49.3)
    p.add_argument("--seconds", type=int, default=120)
    p.add_argument("--step", type=int, default=30)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--cut", type=float, default=0)
    p.add_argument("--algorithm", default="DE0")
    p.add_argument("--folder", type=Path, default=ROOT / "tmp/flow2d")
    a = p.parse_args()
    a.folder.mkdir(exist_ok=True, parents=True)
    meshfile = a.folder / f"mesh{a.area:g}.npz"
    if not meshfile.exists():
        np.savez_compressed(meshfile, **build(a.area))
    path = a.folder / f"A{a.area:g}Q{a.q:g}C{a.cut:g}_{a.algorithm}_T{a.threads}_s{a.seconds}"
    run(
        dict(np.load(meshfile)),
        load_experiment(ROOT / "cycles.yaml"),
        a.q,
        a.cut,
        a.algorithm,
        a.threads,
        a.seconds,
        a.step,
        path,
    )
