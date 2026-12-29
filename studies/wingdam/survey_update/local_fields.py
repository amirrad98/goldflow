"""Water coverage and stress evidence in each reporting zone on a common grid."""

import numpy as np
import pandas as pd
from paired import OUT, PRIOR, scenario
from scripts.slot_cells import quantiles, reduction

from goldflow.hydrology.streamlines import Triangles
from goldflow.mesh_cycles import read_cells
from goldflow.particles import critical_shear


def describe(case):
    exp, archive = scenario(case)
    m = read_cells(exp, archive)
    mesh = Triangles(m["xy"], m["cells"], m["s"] < 0, m["s"] >= m["length"])
    surface = {"combined": "area", "original": "point", "relief": "relief"}[case]
    with np.load(archive) as data:
        z = data["z"]
        np.testing.assert_allclose(data["areas"], mesh.area, rtol=0, atol=1e-8)
    with np.load(OUT / "flow/cells.npz") as fresh, np.load(PRIOR / "flow/cells.npz") as old:
        np.testing.assert_array_equal(old["q"], m["q"])
        np.testing.assert_array_equal(old["cells"], m["cells"])
        np.testing.assert_array_equal(fresh["z_point"], old["z"])
        g = fresh["ground_area_fraction"]
        any_return = fresh["any_area_fraction"]
        tile = fresh["tile_area_fraction"]
        change = z - old["z"]
        from_mean = z - fresh["z"]
    q = m["q"]
    peak = np.argmax(q)
    route = np.stack([mesh.route_mask(v) for v in m["active"]])
    assert np.logical_or(~route, m["active"]).all()
    always = route.all(axis=0)
    sometimes = route.any(axis=0)
    zones = np.floor(20 * m["s"] / m["length"]).astype(int) + 1
    linear = np.stack(
        [
            mesh.vertex_stress(v.astype(float), wet).mean(axis=1)
            for v, wet in zip(m["tau"], route, strict=True)
        ]
    )
    np.testing.assert_allclose(linear @ mesh.area, (m["tau"] * route) @ mesh.area, rtol=1e-10)
    rows = []
    exposure = []
    for k in range(1, 21):
        match = (zones == k) & mesh.inside
        any_wet = match & sometimes
        through = match & always
        core = match & route[peak]
        a = mesh.area[core]
        w = mesh.area[through]

        def as_mean(x, subset=core, weights=a):
            return np.average(x[subset], weights=weights)

        h = m["h"][peak].astype(float)
        velocity = np.hypot(m["hu"][peak, core], m["hv"][peak, core]) / h[core]
        rows.append(
            {
                "surface": surface,
                "zone": k,
                "ever_connected_area_m2": mesh.area[any_wet].sum(),
                "always_connected_area_m2": w.sum(),
                "crest_area_m2": a.sum(),
                "crest_cells": core.sum(),
                "crest_q_m3_s": q[peak],
                "crest_mean_depth_m": as_mean(h),
                "crest_mean_speed_m_s": np.average(velocity, weights=a),
                "crest_mean_stress_pa": as_mean(m["tau"][peak]),
                "crest_median_stress_pa": quantiles(m["tau"][peak, core], a)[1],
                "mean_abs_change_from_point_m": as_mean(abs(change)),
                "mean_change_from_point_m": as_mean(change),
                "mean_change_from_area_m": as_mean(from_mean),
                "pixel_ground_pct": 100 * as_mean(g),
                "pixel_any_pct": 100 * as_mean(any_return),
                "pixel_covered_pct": 100 * as_mean(tile),
            }
        )
        for name, values in [("cell", m["tau"]), ("linear", linear)]:
            local = values[:, through].astype(float)
            high = local.max(axis=0)
            for mm in exp.base.particles.diameters_mm:
                crit = critical_shear(0.001 * mm, exp.base.particles.density_kg_m3)
                drops = reduction(high, crit)
                p10, p50, p90 = quantiles(drops, w)
                exposure.append(
                    {
                        "surface": surface,
                        "zone": k,
                        "method": name,
                        "sampling": "whole-cell constant"
                        if name == "cell"
                        else "linear stress at triangle centroid",
                        "diameter_mm": mm,
                        "cells": len(w),
                        "area_m2": w.sum(),
                        "critical_pa": crit,
                        "median_peak_pa": quantiles(high, w)[1],
                        "centroid_no_shelter_pct": 100 * w[drops == 0].sum() / w.sum(),
                        "reduction_p10_pct": p10,
                        "reduction_p50_pct": p50,
                        "reduction_p90_pct": p90,
                        "peak_not_at_largest_q_pct": 100 * w[high > local[peak]].sum() / w.sum(),
                    }
                )
    return pd.DataFrame(rows), pd.DataFrame(exposure)


def main():
    entries = [describe(c) for c in ("original", "combined", "relief")]
    folder = OUT / "observations"
    folder.mkdir(exist_ok=True, parents=True)
    for k, tab in zip(["water", "shelter"], zip(*entries), strict=True):
        v = pd.concat(tab, ignore_index=True)
        v.to_csv(folder / (k + ".csv"), index=False, float_format="%.11g")
        print(v.loc[(v.surface == "area") & v.zone.isin([8, 18])].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
