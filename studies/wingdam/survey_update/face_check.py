"""Check saved occupants, cell interfaces and crest mobility without rerunning transport."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import shapely as sh
from numpy.testing import assert_array_equal as equal
from paired import METHODS, OUT, SCENES, SEEDS, ZONES, scenario

from goldflow.core.models import State
from goldflow.hydrology.streamlines import Triangles
from goldflow.mesh_cycles import read_cells
from goldflow.particles.physics import critical_shear


def residents(folder, line, digest):
    """Rebuild the inventory by parcel, then spot-check full daily paths for the first seed."""
    meta = json.loads((folder / "experiment.json").read_text())
    equal(meta["input_hashes"]["mesh"], digest)
    with np.load(folder / "residents.npz") as data:
        pop = pd.DataFrame(dict(data))
    if pop.duplicated(["seed", "id"]).any() or pop.seed.nunique() != SEEDS:
        raise ValueError("Incomplete or duplicate resident IDs")
    station = sh.line_locate_point(line, sh.points(pop.x_m, pop.y_m))
    np.testing.assert_allclose(station, pop.station_m, rtol=0, atol=1e-6)
    equal(pop.zone, np.searchsorted(np.linspace(0, line.length, 21), station, "right").clip(1, 20))
    summary = pd.read_csv(folder / "zones_by_seed.csv").set_index(["seed", "zone"])
    for day in (2, 3, 35, 70, 105):
        kept = (pop.first_restart_day == 0) | (pop.first_restart_day > day)
        if day >= 35:
            equal(kept, pop[f"held_d{day}"])
        counts = pop[kept].groupby(["seed", "zone"]).size().reindex(summary.index, fill_value=0)
        equal(counts, summary["anchor_n" if day == 2 else f"same_d{day}_n"])

    pop["reference"] = pop.seed == meta["first_seed"]
    first = pop[pop.reference]
    with np.load(folder / "trajectories.npz") as t:
        d, state, restart = t["distance_m"], t["states"], t["remobilizations"]
        resting = np.isin(state, [State.DEPOSITED, State.TRAPPED]) & (d > 0)
        equal(np.flatnonzero(resting[1]), first.id)
        equal(t["entries"][d == 0], 0)
        exited = state == State.EXITED
        equal(exited[:-1] & ~exited[1:], False)
        ids = first.id.to_numpy()
        same = restart[1:, ids] == restart[1, ids]
        equal(np.where(same.all(axis=0), 0, (~same).argmax(axis=0) + 2), first.first_restart_day)
        equal(resting[1:, ids][same], True)
        equal((d[1:, ids] - d[1, ids])[same], 0)
        pop["one_entry_covered"] = False
        pop.loc[first.index, "one_entry_covered"] = (t["entries"][1, ids] == 1) & (
            t["cover_m"][1:, ids] > 0
        ).all(axis=0)
        if "xy" in t:
            xy = t["xy"]
            equal((xy[1:, ids] - xy[1, ids])[same], 0)
            pop["reference_cell"] = -1
            pop.loc[first.index, "reference_cell"] = t["cell"][1, ids]
    return pop[pop.zone.isin(ZONES)].reset_index(drop=True)


def inspect_mesh(pop, method, grains, mesh, tree, m, wet, peak):
    """Keep both plausible triangles at faces. No assignment to an arbitrary nearest cell."""
    xy = pop[["x_m", "y_m"]].to_numpy() - m["origin"]
    i, c = tree.query(sh.points(xy), predicate="dwithin", distance=1e-6)
    equal(np.unique(i), np.arange(len(pop)))
    equal(np.bincount(i, weights=pop.reference_cell.to_numpy()[i] == c), pop.reference)
    pop["face"] = np.bincount(i) > 1

    def any_cell(flag):
        return np.bincount(i, weights=flag, minlength=len(pop)) > 0

    ever_off = (~wet[:, c]).any(axis=0)
    pop["off_possible"] = any_cell(ever_off)
    pop["off_certain"] = ~any_cell(~ever_off)
    max_off_q = np.full(len(pop), -np.inf)
    np.maximum.at(max_off_q, i, np.where(~wet[:, c], m["q"][:, None], -np.inf).max(axis=0))
    pop["inactive_up_to"] = np.where(np.isfinite(max_off_q), max_off_q, np.nan)
    k = m["q"].argmax()
    flowing = peak.active & (peak.flux.max(axis=1) > 1e-11) & (np.hypot(m["hu"][k], m["hv"][k]) > 0)
    pop["stalled"] = any_cell(~flowing[c])
    tau = m["tau"][k, c]
    if method == "linear":
        vertices = mesh.v[c]
        axes = (vertices[:, 1:] - vertices[:, :1]).transpose(0, 2, 1)
        uv = np.linalg.solve(axes, (xy[i] - vertices[:, 0])[..., None])[..., 0]
        weights = np.column_stack([1 - uv.sum(axis=1), uv])
        tau = (mesh.vertex_stress(m["tau"][k], wet[k])[c] * weights).sum(axis=1)
    limit = critical_shear(
        pop.diameter_mm.to_numpy() * 0.001, grains.density_kg_m3, nu=grains.kinematic_viscosity_m2_s
    )
    pop["weak"] = any_cell(tau <= limit[i] * (1 + (1e-10 if method == "linear" else 0)))


def check(case):
    exp, path = scenario(case)
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    line = sh.LineString(np.vstack([exp.network.start, exp.network.end[-1]]))
    m = read_cells(exp, path)
    mesh = Triangles(m["xy"], m["cells"], m["s"] < 0, m["s"] >= m["length"])
    tree = sh.STRtree(sh.polygons(mesh.v))
    wet = np.stack([mesh.route_mask(active) for active in m["active"]])
    k = m["q"].argmax()
    peak = mesh.project(*[m[key][k] for key in ("active", "h", "hu", "hv")], m["q"][k])
    equal(peak.active, wet[k])
    for method in METHODS:
        pop = residents(OUT / "runs" / case / method, line, digest)
        if method != "reach":
            inspect_mesh(pop, method, exp.base.particles, mesh, tree, m, wet, peak)
        for zone in ZONES:
            g = pop[pop.zone == zone]
            held = g[g.held_d105]
            covered = g[g.anchor_cover_m > 0]
            bare = g[g.anchor_cover_m == 0]
            row = {
                "case": case,
                "method": method,
                "zone": zone,
                "peak_q_m3_s": m["q"][k],
                "anchor_n": len(g),
                "held_n": len(held),
                "held_pct": 100 * g.held_d105.mean(),
                "covered_anchor_n": len(covered),
                "covered_anchor_held_n": covered.held_d105.sum(),
                "covered_anchor_held_pct": 100 * covered.held_d105.mean(),
                "bare_anchor_n": len(bare),
                "bare_restart_d3_n": bare.first_restart_day.eq(3).sum(),
                "held_covered_d105_n": (held.cover_d105_m > 0).sum(),
                "held_3mm_n": held.diameter_mm.eq(3).sum(),
                "reference_held_n": held.reference.sum(),
                "reference_held_one_entry_covered_n": held.one_entry_covered.sum(),
                "held_min_to_outlet_m": line.length - held.station_m.max(),
            }
            if method != "reach":
                row.update(
                    bare_face_n=bare.face.sum(),
                    bare_face_restart_d3_n=(bare.face & bare.first_restart_day.eq(3)).sum(),
                    held_face_n=held.face.sum(),
                    held_ever_inactive_min_n=held.off_certain.sum(),
                    held_ever_inactive_max_n=held.off_possible.sum(),
                    held_max_inactive_q_m3_s=held.inactive_up_to.max(),
                    held_possible_stall_peak_n=held.stalled.sum(),
                    held_possible_subcritical_peak_n=held.weak.sum(),
                )
            yield row


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all", action="store_true", help="Check all four archived scenes")
    parser.add_argument("--output", type=Path, default=OUT / "observations/face_check.csv")
    args = parser.parse_args()
    cases = SCENES if args.all else ("combined",)
    data = pd.DataFrame(row for case in cases for row in check(case))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    data.to_csv(args.output, index=False, float_format="%.12g")
    print(len(data), "rows written to", args.output)
