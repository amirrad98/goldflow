"""Local shear reduction needed by already lodged grains. No exposure map is assumed."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

from goldflow.cycles import load_experiment
from goldflow.hydrology import RHO, G
from goldflow.hydrology.streamlines import Triangles
from goldflow.mesh_cycles import read_cells
from goldflow.particles import critical_shear

STUDY = Path(__file__).resolve().parents[1]
OUT = STUDY.parents[1] / "outputs/wingdam_cycles"


def thresholds(folder, exp):
    """Take the reach run's thresholds and verify diameter, density and reach coverage."""
    rock = pd.read_csv(folder / "rock_screen.csv")
    lookup = rock.pivot(index="diameter_mm", columns="reach", values="critical_pa")
    particles = exp.base.particles
    np.testing.assert_array_equal(lookup.index, sorted(particles.diameters_mm))
    np.testing.assert_array_equal(lookup.columns, np.arange(len(exp.network.length_m)))
    expected = critical_shear(lookup.index.to_numpy() * 0.001, particles.density_kg_m3)
    np.testing.assert_allclose(lookup, np.broadcast_to(expected[:, None], lookup.shape), rtol=1e-12)
    return lookup[0].to_dict()


def local_peaks(folder, exp):
    """Summarize cells connected between the two cuts at every distinct discharge."""
    source = folder / "flow/cells.npz"
    m = read_cells(exp, source)
    q = m["q"]
    if len(q) != 29 or q[-1] != 49.3:
        raise ValueError("Require the complete main 1939 discharge window")
    mesh = Triangles(m["xy"], m["cells"], m["s"] < 0, m["s"] >= m["length"])
    with np.load(source, allow_pickle=False) as archive:
        area = archive["areas"]
        # Allow roundoff between the archived solver areas and recomputed determinants.
        np.testing.assert_allclose(mesh.area, area, rtol=0, atol=1e-9)
    masks = np.stack([mesh.route_mask(active) for active in m["active"]])
    flux = pd.read_csv(folder / "paths/flux_projection.csv")
    np.testing.assert_array_equal(q, flux.q_m3_s)
    np.testing.assert_array_equal(masks.sum(axis=1), flux.connected)
    ids = np.flatnonzero(masks.all(axis=0))
    np.testing.assert_array_equal(m["active"][:, ids], True)
    np.testing.assert_array_equal(mesh.inside[ids], True)
    print(f"{area[masks.any(axis=0)].sum():,.2f} m² connected at least once")
    # Always project on the full routed mask at this flow before selecting the common cells.
    linear = np.empty((len(q), len(ids)))
    roughness = exp.network.manning_n[m["r"]]
    # Independently reconstruct centroid values by sparse cell-to-node incidence.
    incidence = csr_matrix(
        (np.ones(mesh.cells.size), mesh.cells.ravel(), np.arange(0, mesh.cells.size + 1, 3)),
        shape=(len(mesh.area), len(m["xy"])),
    )
    target = incidence[ids]
    for i, wet in enumerate(masks):
        tau = m["tau"][i].astype(float)
        h, hu, hv = (m[key][i, wet].astype(float) for key in ("h", "hu", "hv"))
        speed = np.hypot(hu, hv) / h
        expected = RHO * G * (roughness[wet] * speed) ** 2 / np.cbrt(h)
        np.testing.assert_allclose(tau[wet], expected, rtol=5e-7, atol=1e-7)
        centroid = mesh.vertex_stress(tau, wet).mean(axis=1)
        np.testing.assert_allclose(
            np.sum(mesh.area * centroid), np.sum(mesh.area[wet] * tau[wet]), rtol=1e-12
        )
        linear[i] = centroid[ids]
        nodal_area = incidence.T @ (mesh.area * wet)
        total = incidence.T @ (mesh.area * wet * tau)
        nodal = total / np.where(nodal_area > 0, nodal_area, 1)
        np.testing.assert_allclose(linear[i], target @ nodal / 3, rtol=1e-12)
    zones = 1 + np.floor(m["s"][ids] * 20 / m["length"]).astype(int)
    np.testing.assert_array_equal(np.unique(zones), np.arange(1, 21))
    table = pd.DataFrame({"cell": ids, "zone": zones, "area_m2": area[ids]})
    for prefix, values in (("", m["tau"][:, ids].astype(float)), ("linear_", linear)):
        # In case of an exact tie, prefer the largest discharge. A smaller Q
        # is reported only if its shear strictly exceeds that at max Q.
        peak_index = len(q) - 1 - values[::-1].argmax(axis=0)
        peak = values[peak_index, np.arange(len(ids))]
        np.testing.assert_array_equal(peak, values.max(axis=0))
        np.testing.assert_array_equal(q[peak_index] != q[-1], peak > values[-1])
        table[prefix + "peak_pa"] = peak
        table[prefix + "peak_q_m3_s"] = q[peak_index]
    return table, q[-1]


def reduction(peak, critical):
    """Minimum percent attenuation under the shear-only K = 1 threshold."""
    transmitted = np.ones_like(peak, dtype=float)
    np.divide(critical, peak, out=transmitted, where=peak > critical)
    result = 100 * (1 - transmitted)
    np.testing.assert_allclose(
        peak * (1 - result / 100), np.minimum(critical, peak), rtol=1e-12, atol=1e-12
    )
    return result


def quantiles(values, weights):
    """Inverse area-weighted empirical CDF. No interpolation across cells."""
    order = np.argsort(values)
    cumulative = np.cumsum(weights[order])
    cuts = cumulative[-1] * np.array([0.1, 0.5, 0.9])
    result = values[order[np.searchsorted(cumulative, cuts)]]
    for value, cut in zip(result, cuts, strict=True):
        if weights[values < value].sum() > cut + 1e-9:
            raise ValueError("Too much area below reported percentile")
        if weights[values <= value].sum() < cut - 1e-9:
            raise ValueError("Too little area at or below reported percentile")
    return result


def calculate(folder=OUT):
    exp = load_experiment(STUDY / "cycles.yaml")
    critical = thresholds(folder, exp)
    cells, largest = local_peaks(folder, exp)
    records = []
    for mm, limit in critical.items():
        suffix = f"{mm:g}".replace(".", "p") + "mm_pct"
        for prefix in ("", "linear_"):
            cells[prefix + "reduction_" + suffix] = reduction(
                cells[prefix + "peak_pa"].to_numpy(), limit
            )
            stats = quantiles(
                cells[prefix + "reduction_" + suffix].to_numpy(), cells.area_m2.to_numpy()
            )
            mode = "linear" if prefix else "cell"
            print(f"{mm:g} mm {mode} · area p10, median, p90 (%)", stats.round(3))
        for zone, group in cells.groupby("zone"):
            area = group.area_m2.to_numpy()
            record = {
                "zone": zone,
                "diameter_mm": mm,
                "critical_pa": limit,
                "cells": len(group),
                "area_m2": area.sum(),
            }
            for prefix in ("", "linear_"):
                off_peak = group[prefix + "peak_q_m3_s"].to_numpy() != largest
                record[prefix + "off_peak_area_pct"] = 100 * area[off_peak].sum() / area.sum()
                values = group[prefix + "reduction_" + suffix].to_numpy()
                for p, v in zip((10, 50, 90), quantiles(values, area), strict=True):
                    record[f"{prefix}reduction_p{p}_pct"] = v
            records.append(record)
    zones = pd.DataFrame(records).sort_values(["zone", "diameter_mm"])
    totals = zones.groupby("diameter_mm")
    np.testing.assert_allclose(totals.area_m2.sum(), cells.area_m2.sum())
    np.testing.assert_array_equal(totals.cells.sum(), len(cells))
    cells.to_csv(folder / "slot_cells.csv", index=False)
    zones.to_csv(folder / "slot_zones.csv", index=False)
    print(f"{len(cells):,} always connected cells covering {cells.area_m2.sum():,.2f} m²")
    for prefix in ("", "linear_"):
        q = cells[prefix + "peak_q_m3_s"]
        pct = 100 * np.average(q < largest, weights=cells.area_m2)
        mode = "Linear" if prefix else "Cell"
        print(f"{mode} shear peaked at a lower discharge over {pct:.2f}% of area")
    print(zones.query("zone in [5, 8, 18] and diameter_mm in [1, 3]").to_string(index=False))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=OUT)
    calculate(parser.parse_args().output)
