"""Check conservation, retain connected flow, then reduce cell solutions to reach fields."""

import argparse
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import breadth_first_order, connected_components

from goldflow.cycles import load_experiment
from goldflow.hydrology.unstructured import aggregate_cells, bottom_stress
from goldflow.particles import critical_shear

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT.parents[1] / "outputs" / "wingdam_cycles"
NODES = [7.99, 11, 12.1, 13.1, 15.9, 21.3, 22.4, 27.4, 34.5, 44.7, 49.3]
FINE = [7.99, 11, 21.3, 22.4, 49.3]


class Corridor:
    def __init__(self, mesh):
        self.m = mesh
        self.digest = hashlib.sha256(mesh["cells"].tobytes() + mesh["xy"].tobytes()).hexdigest()
        cells = mesh["cells"]
        self.inside = (mesh["s"] >= 0) & (mesh["s"] < mesh["length"])
        # Neighbours share an edge. Vertex-only contacts cannot pass water between cells.
        sides = np.sort(
            np.stack((cells, np.roll(cells, 1, axis=1)), axis=2).reshape((-1, 2)), axis=1
        )
        key = sides[:, 0] * np.int64(len(mesh["xy"])) + sides[:, 1]
        order = np.argsort(key)
        pairs = np.nonzero(np.diff(key[order]) == 0)[0]
        self.aa, self.bb = order[pairs] // 3, order[pairs + 1] // 3
        # A directed diagnostic at the sharpest first-crest threshold transition.
        # Orient each shared-edge normal from the first cell to the second.
        tri = mesh["xy"][cells].mean(axis=1)
        vectors = np.diff(mesh["xy"][sides[order[pairs]]], axis=1)[:, 0]
        normals = vectors[:, ::-1] * [1, -1]
        sign = np.sign(((tri[self.bb] - tri[self.aa]) * normals).sum(axis=1))
        self.normals = normals * sign[:, None]
        edge = np.ones(len(order), bool)
        edge[pairs] = False
        edge[pairs + 1] = False
        self.wall = np.intersect1d(order[edge] // 3, np.flatnonzero(self.inside))

    def passage(self, active, hu, hv, tau, area, threshold):
        """Do above-threshold flow cells span the local 3 mm slowdown near 612 m?"""
        r = self.m["r"]
        momentum = np.column_stack([hu, hv])
        forward = (momentum * self.m["unit"][r]).sum(axis=1)
        local = active & (r == 41) & (forward > 0)
        weight = area[local] * forward[local]
        fraction = np.average(tau[local] > threshold, weights=weight)
        allowed = active & (tau > threshold) & (forward > 0) & (r >= 40) & (r <= 42)
        ok = allowed[self.aa] & allowed[self.bb]
        a, b = self.aa[ok], self.bb[ok]
        m = ((momentum[a] + momentum[b]) * self.normals[ok]).sum(axis=1)
        start = np.flatnonzero(allowed & (r == 40))
        # A virtual source connects all upstream candidate cells.
        i = np.r_[a[m > 0], b[m < 0], np.full(len(start), len(r), int)]
        j = np.r_[b[m > 0], a[m < 0], start]
        graph = csr_matrix((np.ones(len(i)), (i, j)), shape=(len(r) + 1,) * 2)
        seen = breadth_first_order(graph, len(r), directed=True, return_predecessors=False)[1:]
        return fraction, bool(np.any(r[seen] == 42))

    def connected(self, h):
        wet = h > 0.02
        link = wet[self.aa] & wet[self.bb]
        adj = csr_matrix(
            (np.ones(link.sum(), np.int8), (self.aa[link], self.bb[link])), shape=(len(h), len(h))
        )
        _, comp = connected_components(adj, directed=False)
        feeds = self.m["feed"]
        feeds = feeds[wet[feeds]]
        if len(feeds) == 0:
            raise ValueError("No wetted inlet")
        active = wet & np.isin(comp, comp[feeds])
        if not np.any(active[self.m["edge_i"]]):
            raise ValueError("Discharge has no continuous wet path from feed to outlet")
        return active

    def reduce(self, net, state, density=19320):
        m = self.m
        h, hu, hv = (state[k] for k in ("h", "hu", "hv"))
        active = self.connected(h)
        k = active & self.inside
        tab = aggregate_cells(
            net, m["r"][k], state["areas"][k], h[k], hu[k], hv[k], float(state["q"])
        )
        tau = bottom_stress(h, hu, hv, net.manning_n[m["r"]])
        threshold = critical_shear(0.003, density)
        fraction, path = self.passage(active, hu, hv, tau, state["areas"], threshold)
        active_wall = self.wall[active[self.wall]]
        stats = {
            "critical_3mm_pa": threshold,
            "r41_mean_pa": tab.shear_pa.iloc[41],
            "r41_fraction_above": fraction,
            "r41_connected_above": path,
            "active_cells": active.sum(),
            "connected_m3": (h[active] * state["areas"][active]).sum(),
            "connected_wall_cells": len(active_wall),
            "wall_depth_max_m": h[active_wall].max(initial=0),
            "velocity_median_m_s": tab.velocity_m_s.median(),
            "shear_median_pa": tab.shear_pa.median(),
            "area_shear_median_pa": tab.area_shear_pa.median(),
            "cells_min": tab.wet_cells.min(),
            "reverse_median": tab.reverse_to_forward.median(),
            "reverse_max": tab.reverse_to_forward.max(),
            **{
                f"flux_proxy_p{p}_m3_s": tab.centroid_flux_proxy_m3_s.quantile(p / 100)
                for p in (5, 50, 95)
            },
        }
        return tab, stats, active, tau


def collect(folder, exp, qs, output=None, name="main"):
    geometry = Corridor(dict(np.load(folder / "mesh.npz")))
    tables = []
    logs = []
    checks = []
    snapshots = []
    for q in sorted(set(qs)):
        key = f"Q{round(q * 100):04d}"
        log = pd.read_csv(folder / f"{key}.csv")
        with np.load(folder / f"{key}.npz") as src:
            state = dict(src)
        if (
            state["mesh"] != geometry.digest
            or float(state["q"]) != q
            or not (log.q_m3_s == q).all()
            or state["alg"] != "DE1"
            or float(state["cut"]) != (0.30 if name == "cut" else 0.0)
        ):
            raise ValueError("Wrong solver, grid, bed or discharge")
        last = log.tail(3)
        if (
            len(last) < 3
            or last.t_s.iloc[-1] < 2040
            or not (last.outflow_m3_s.div(q).sub(1).abs() < 0.005).all()
            or not (last.l1_volume_fraction < 0.01).all()
            or log.error_m3.abs().max() > 1e-7 * log.source_m3.iloc[-1]
            or not np.allclose(log.source_m3, log.t_s * q, rtol=1e-8, atol=1e-9)
        ):
            raise ValueError(f"Convergence check failed for {folder} at {q} m³/s")
        table, stats, active, tau = geometry.reduce(
            exp.network, state, exp.base.particles.density_kg_m3
        )
        tables.append(table)
        logs.append(log.drop(columns="wall_s"))
        checks.append(
            dict(
                q_m3_s=q,
                triangles=len(active),
                time_s=last.t_s.iloc[-1],
                peak_abs_error_m3=log.error_m3.abs().max(),
                final_error_ratio=abs(last.error_m3.iloc[-1] / last.source_m3.iloc[-1]),
                normalized_volume_change=last.l1_volume_fraction.max(),
                max_q_error_pct=100 * last.outflow_m3_s.div(q).sub(1).abs().max(),
                outflow_m3_s=last.outflow_m3_s.iloc[-1],
                outlet_stage_m=last.outlet_stage_m.iloc[-1],
                total_m3=last.volume_m3.iloc[-1],
                **stats,
            )
        )
        if output:
            snapshots.append([state["h"], state["hu"], state["hv"], tau, active])
    reduced = pd.concat(tables, ignore_index=True)
    audit = pd.DataFrame(checks)
    if output:
        output.mkdir(exist_ok=True, parents=True)
        audit.to_csv(output / f"{name}_audit.csv", index=False)
        pd.concat(logs).to_csv(output / f"{name}_balance.csv", index=False)
        if snapshots:
            # Archive cell data with all q, positions and connectivity for map and independent analysis.
            data = {
                key: np.asarray(values, dtype=np.float32 if key != "active" else bool)
                for key, values in zip(("h", "hu", "hv", "tau", "active"), zip(*snapshots))
            }
            support = dict(geometry.m)
            if name == "cut":
                support["z_dem"] = support["z"]
                support["z"] = state["z"]
            np.savez_compressed(
                output / ("cells.npz" if name == "main" else f"{name}_cells.npz"),
                q=audit.q_m3_s.to_numpy(),
                crs=exp.crs,
                solver="ANUGA DE1",
                reach_fields_sha256=hashlib.sha256(
                    reduced.to_csv(index=False, float_format="%.12g", lineterminator="\n").encode()
                ).hexdigest(),
                **data,
                areas=state["areas"],
                **support,
            )
    return reduced, audit


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--input", type=Path, default=ROOT / "tmp/hydraulic")
    p.add_argument("--output", type=Path, default=OUT / "flow")
    p.add_argument(
        "--case", choices=("main", "cut", "coarse", "fine", "control1938", "all"), default="all"
    )
    args = p.parse_args()
    for name, folder, filename in (
        ("main", "a8w85c0", "fields.csv"),
        ("cut", "a8w85c30", "cut.csv"),
        ("coarse", "a16w85c0", "coarse.csv"),
        ("fine", "a4w85c0", "fine.csv"),
        ("control1938", "a8w85c0", "control1938.csv"),
    ):
        if args.case in (name, "all"):
            exp = load_experiment(
                ROOT / ("control1938.yaml" if name == "control1938" else "cycles.yaml")
            )
            table, audit = collect(args.input / folder, exp, exp.days.q_m3_s, args.output, name)
            table.to_csv(ROOT / "hydro2d" / filename, index=False, float_format="%.12g")
            print(
                name,
                "solutions",
                len(audit),
                "max outlet mismatch %",
                audit.max_q_error_pct.max(),
                "max volume residual",
                audit.peak_abs_error_m3.max(),
            )
