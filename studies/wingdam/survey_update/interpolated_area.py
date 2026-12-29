"""Bed area below a fixed mobility threshold throughout the 1939 water record.

Use the same wet corridor, vertex stresses and zone assignment as local_fields.
Clip at each discharge before computing area. A linear interpolation of the
maximum vertex stresses would combine peaks that happened on different days.
"""

import argparse
from math import fsum
from pathlib import Path

import numpy as np
import pandas as pd

from goldflow.hydrology.streamlines import Triangles
from goldflow.mesh_cycles import read_cells
from goldflow.particles import critical_shear

SURFACES = {"original": "point", "combined": "area", "relief": "relief"}
ATTENUATIONS = {
    "no_shelter_pct": 0,
    "attenuation_50_pct": 50,
    "attenuation_90_pct": 90,
    "attenuation_95_pct": 95,
}


def _clip_triangle(excess):
    """Intersect stress half-planes in a reference triangle of area 1/2."""
    polygon = [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)]
    for a, b, c in excess.tolist():
        clipped = []
        x, y = polygon[-1]
        old = (1 - x - y) * a + x * b + y * c
        for u, v in polygon:
            new = (1 - u - v) * a + u * b + v * c
            if old < 0 < new or new < 0 < old:
                t = old / (old - new)
                clipped.append((x + t * (u - x), y + t * (v - y)))
            if new <= 0:
                clipped.append((u, v))
            x, y, old = u, v, new
        if len(clipped) < 3:
            return 0.0
        polygon = clipped
    # Twice the polygon area is the fractional area, invariant under affine maps.
    return abs(
        fsum(polygon[i - 1][0] * y - polygon[i - 1][1] * x for i, (x, y) in enumerate(polygon))
    )


def fractions(stress, threshold):
    """Fraction meeting tau <= threshold on every day, per triangle.

    stress[cell, flow, vertex] and threshold share pressure units.
    """
    v = np.asarray(stress, dtype=float)
    if (
        v.ndim != 3
        or v.shape[-1] != 3
        or v.shape[1] == 0
        or not np.isfinite(v).all()
        or np.any(v < 0)
        or not np.isfinite(threshold)
        or threshold < 0
    ):
        raise ValueError("Require finite nonnegative triangle stresses and threshold")
    cuts = (v > threshold).any(axis=2)
    entire = ~cuts.any(axis=1)
    excluded = (v.min(axis=2) > threshold).any(axis=1)
    result = entire.astype(float)
    for i in np.flatnonzero(~(entire | excluded)):
        result[i] = _clip_triangle(v[i, cuts[i]] - threshold)
    if np.any(result > 1 + 1e-12):
        raise ArithmeticError("Clipped area exceeds the triangle")
    return np.minimum(result, 1.0)


def describe(case):
    from paired import scenario

    exp, archive = scenario(case)
    grain = exp.base.particles
    if exp.config.viscosity_file is not None:
        raise ValueError("This diagnostic requires a time-independent critical stress")
    m = read_cells(exp, archive)
    mesh = Triangles(m["xy"], m["cells"], m["s"] < 0, m["s"] >= m["length"])
    route = np.stack([mesh.route_mask(v) for v in m["active"]])
    keep = mesh.inside & route.all(axis=0)
    zone = np.floor(20 * m["s"][keep] / m["length"]).astype(int) + 1
    weight = mesh.area[keep]
    cells = np.bincount(zone, minlength=21)[1:]
    if len(cells) != 20 or np.any(cells == 0):
        raise ValueError("Expected an always-connected area in all 20 zones")
    area = np.bincount(zone, weights=weight)[1:]
    # Neighbouring wet cells contribute to the interpolation even when they
    # are disconnected on another day. Apply keep only after vertex projection.
    stress = np.stack(
        [
            mesh.vertex_stress(tau.astype(float), wet)[keep]
            for tau, wet in zip(m["tau"], route, strict=True)
        ],
        axis=1,
    )
    rows = []
    for mm in grain.diameters_mm:
        crit = critical_shear(0.001 * mm, grain.density_kg_m3, nu=grain.kinematic_viscosity_m2_s)
        table = pd.DataFrame(
            {
                "surface": SURFACES[case],
                "zone": np.arange(1, 21),
                "diameter_mm": mm,
                "cells": cells,
                "area_m2": area,
                "critical_pa": crit,
            }
        )
        for column, attenuation in ATTENUATIONS.items():
            ratios = fractions(stress, crit / (1 - attenuation / 100))
            covered = np.bincount(zone, weights=ratios * weight)[1:]
            table[column] = 100 * covered / area
        if np.any(np.diff(table[list(ATTENUATIONS)], axis=1) < -1e-10):
            raise ArithmeticError("Area decreased under greater attenuation")
        rows.append(table)
    return pd.concat(rows).sort_values(["zone", "diameter_mm"])


def main():
    from paired import OUT

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cases", nargs="+", choices=SURFACES, default=list(SURFACES))
    parser.add_argument("--output", type=Path, default=OUT / "observations/linear_area.csv")
    args = parser.parse_args()
    if len(set(args.cases)) != len(args.cases):
        parser.error("Supply each case once")
    data = pd.concat([describe(name) for name in args.cases], ignore_index=True)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    data.to_csv(args.output, index=False, float_format="%.11g")
    print(data.loc[data.zone.isin([8, 18])].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
