"""Exchange depth-averaged triangular-mesh solutions with the parcel model.

Each cell is assigned to a projected reach outside this module. Keep the cell
physics in 2-D until shear has been evaluated, then make the projection explicit.
"""

import numpy as np
import pandas as pd

from goldflow.core.models import DrainageNetwork, HydraulicField
from goldflow.hydrology import RHO, G, validate_network


def bottom_stress(depth, hu, hv, roughness, min_depth_m=0.02):
    """Magnitude of vector Manning bed stress in Pa, with a shallow fringe mask."""
    h, hu, hv, n = np.broadcast_arrays(depth, hu, hv, roughness)
    if (
        not np.all(np.isfinite([h, hu, hv, n]))
        or (h < -1e-7).any()
        or (n <= 0).any()
        or not np.isfinite(min_depth_m)
        or min_depth_m <= 0
    ):
        raise ValueError("Check depth, momentum, roughness and wet threshold")
    return np.where(
        h > min_depth_m,
        RHO * G * n**2 * (hu**2 + hv**2) / np.maximum(h, min_depth_m) ** (7 / 3),
        0.0,
    )


def aggregate_cells(net: DrainageNetwork, reach, area, depth, hu, hv, q, min_depth_m=0.02):
    """Compute forward-discharge-weighted effective fields for an ordered line.

    Input arrays should exclude the forced ends outside the study reach. The
    plan-area alternative includes still and reverse-flow cells above the wet
    threshold. The nominal flux proxy measures centroid-sampling discrepancy.
    """
    validate_network(net)
    reach, area, h, hu, hv = (np.asarray(a) for a in (reach, area, depth, hu, hv))
    n = len(net.slope)
    if (
        reach.ndim != 1
        or reach.dtype.kind not in "iu"
        or (reach < 0).any()
        or (reach >= n).any()
        or any(a.shape != reach.shape for a in (area, h, hu, hv))
        or not np.all(np.isfinite(area) & (area > 0))
        or not np.isfinite(q)
        or q <= 0
    ):
        raise ValueError("Invalid cell geometry or discharge")
    tau = bottom_stress(h, hu, hv, net.manning_n[reach], min_depth_m)
    direction = (net.end - net.start) / net.length_m[:, None]
    along = direction[reach, 0] * hu + direction[reach, 1] * hv
    through = area * np.where(h > min_depth_m, along, 0)
    plus = np.maximum(through, 0)
    wet_area = area * (h > min_depth_m)

    def total(weights):
        return np.bincount(reach, weights=weights, minlength=n)

    forward = total(plus)
    if np.any(forward <= 0):
        raise ValueError("Missing forward water flux in a reach. Check mesh alignment or wetting")

    def flux_mean(values):
        return total(plus * values) / forward

    velocity = along / np.maximum(h, min_depth_m)
    effective = flux_mean(tau)
    return pd.DataFrame(
        {
            "discharge_m3_s": q,
            "reach": np.arange(n),
            "x0": net.start[:, 0],
            "y0": net.start[:, 1],
            "x1": net.end[:, 0],
            "y1": net.end[:, 1],
            "depth_m": flux_mean(h),
            "velocity_m_s": flux_mean(velocity),
            "shear_pa": effective,
            "shear_sd_pa": np.sqrt(flux_mean((tau - effective[reach]) ** 2)),
            "area_shear_pa": total(wet_area * tau) / total(wet_area),
            "wet_area_m2": total(wet_area),
            "wet_cells": total((wet_area > 0).astype(int)).astype(int),
            "reverse_to_forward": total(np.maximum(-through, 0)) / forward,
            "centroid_flux_proxy_m3_s": total(through) / net.length_m,
        }
    )


def import_fields(path, net, *, stress_column="shear_pa"):
    """Read a tabulated set of reduced 2-D fields. Never extrapolate or fill absent reaches."""
    data = pd.read_csv(path)
    cols = ["x0", "y0", "x1", "y1"]
    required = {"discharge_m3_s", "reach", "depth_m", "velocity_m_s", stress_column, *cols}
    if (
        not required <= set(data)
        or data.empty
        or not np.isfinite(data[list(required)].to_numpy(float)).all()
    ):
        raise ValueError("Missing or invalid hydraulic column")
    fields = {}
    direction = (net.end - net.start) / net.length_m[:, None]
    for q, group in data.groupby("discharge_m3_s"):
        rows = group.sort_values("reach")
        if (
            q <= 0
            or not np.array_equal(rows.reach, np.arange(len(net.start)))
            or not np.allclose(rows[cols], np.column_stack([net.start, net.end]), atol=1e-5, rtol=0)
        ):
            raise ValueError("2-D field does not cover the configured reaches exactly")
        h = rows.depth_m.to_numpy(float)
        u = rows.velocity_m_s.to_numpy(float)
        tau = rows[stress_column].to_numpy(float)
        if (h <= 0).any() or (u <= 0).any() or (tau < 0).any():
            raise ValueError("Invalid wet channel hydraulics")
        # R≈h is the shallow-water wide-bed convention. Stress comes from cells.
        fields[q] = HydraulicField(h, u, q * net.discharge_fraction, tau, h.copy(), direction)
    return fields
