"""Replay daily particle experiments on an archived triangular water solution."""

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
from pyproj import CRS

from goldflow.cycles import DAY, Replay, hydraulics, renewal_steps, window_stress
from goldflow.hydrology.streamlines import Triangles
from goldflow.particles.mesh import prepare_step, track


def read_cells(exp, path, *, subset=False):
    """Check the geometry, units and association with the reach-scale scour fields."""
    if not exp.config.hydraulic_file:
        raise ValueError("Direct paths require matching reach fields for sediment scour")
    needed = {
        "origin",
        "xy",
        "cells",
        "r",
        "s",
        "length",
        "active",
        "q",
        "h",
        "hu",
        "hv",
        "tau",
        "crs",
        "reach_fields_sha256",
    }
    with np.load(path, allow_pickle=False) as f:
        if missing := needed.difference(f.files):
            raise ValueError("Missing water archive keys: " + ", ".join(sorted(missing)))
        m = {key: f[key] for key in needed}
    if CRS.from_user_input(str(m["crs"])) != CRS.from_user_input(exp.crs):
        raise ValueError("Mesh and terrain coordinate systems differ")
    digest = hashlib.sha256(
        exp.config.hydraulic_file.read_bytes().replace(b"\r\n", b"\n")
    ).hexdigest()
    if str(m["reach_fields_sha256"]) != digest:
        raise ValueError("The cell archive and reach fields do not match")
    n = len(m["cells"])
    q = m["q"]
    if (
        q.ndim != 1
        or not np.isfinite(q).all()
        or (q <= 0).any()
        or (np.diff(q) <= 0).any()
        or not set(exp.days.q_m3_s) <= set(q)
        or (not subset and set(q) != set(exp.days.q_m3_s))
    ):
        raise ValueError("Check cell archive discharges against the forcing window")
    if (
        m["origin"].shape != (2,)
        or m["length"].shape != ()
        or m["xy"].ndim != 2
        or m["xy"].shape[1] != 2
        or not len(m["xy"])
        or m["s"].shape != (n,)
        or m["r"].shape != (n,)
        or not np.isfinite(m["origin"]).all()
        or not np.isfinite(m["s"]).all()
        or not np.isclose(m["length"], exp.stations[-1], rtol=1e-9, atol=1e-5)
        or m["r"].dtype.kind not in "iu"
        or (m["r"] < 0).any()
        or (m["r"] >= len(exp.network.length_m)).any()
    ):
        raise ValueError("Cell stations or reach assignment do not match this domain")
    xy = m["origin"] + m["xy"]
    line = np.vstack((exp.network.start, exp.network.end[-1]))
    stations = exp.stations
    s = np.clip(m["s"], 0, stations[-1])
    if (
        np.any(line < xy.min(axis=0) - 1e-5)
        or np.any(line > xy.max(axis=0) + 1e-5)
        or np.any(s < stations[m["r"]] - 1e-5)
        or np.any(s > stations[m["r"] + 1] + 1e-5)
    ):
        raise ValueError("Check the mesh origin and cell-to-reach stations")
    if (
        any(m[k].shape != (len(q), n) for k in ("active", "h", "hu", "hv", "tau"))
        or m["active"].dtype != np.bool_
    ):
        raise ValueError("Expected one field and active mask per discharge and cell")
    if (
        any(not np.isfinite(m[k]).all() for k in ("h", "hu", "hv", "tau"))
        or (m["h"] < 0).any()
        or (m["tau"] < 0).any()
    ):
        raise ValueError("Require finite water fields and nonnegative depths and shear stresses")
    return m


def trajectories(
    exp,
    path,
    folder,
    seeds,
    *,
    subset=False,
    start_at=0,
    smooth_stress=False,
    linear_stress=False,
    slot_survey=None,
):
    """Reuse each daily solution across seeds. Archive the face flux diagnostics."""
    if exp.bed.pockets:
        raise ValueError("Direct paths require mapped polygons in place of reach-only slots")
    m = read_cells(exp, path, subset=subset)
    flows = hydraulics(exp)
    tau = window_stress(exp.network, np.array([f.shear_pa for f in flows]), exp.config.scour_span_m)
    shear = np.tile(tau, (exp.config.blocks, 1))
    params = exp.base.particles.model_copy(update={"release_window_s": exp.config.release_window_s})
    mesh = Triangles(m["xy"], m["cells"], m["s"] < 0, m["s"] >= m["length"])
    table = {}
    diagnostics = {}
    nu = (
        exp.days.nu_m2_s
        if "nu_m2_s" in exp.days
        else np.full(len(exp.days), params.kinematic_viscosity_m2_s)
    )
    schedule = list(zip(exp.days.q_m3_s, nu, strict=True))
    for q, viscosity in sorted(set(schedule)):
        i = np.searchsorted(m["q"], q)
        table[q, viscosity] = prepare_step(
            mesh,
            *[m[k][i] for k in ("active", "h", "hu", "hv", "tau")],
            q,
            params.model_copy(update={"kinematic_viscosity_m2_s": viscosity}),
            smooth_stress=smooth_stress,
            linear_stress=linear_stress,
        )
        diagnostics[q] = table[q, viscosity].direction.diagnostics
    steps = [table[key] for key in schedule] * exp.config.blocks
    folder = Path(folder)
    folder.mkdir(exist_ok=True, parents=True)
    pd.DataFrame(list(diagnostics.values())).to_csv(folder / "flux_projection.csv", index=False)
    for j in range(start_at, seeds):
        seed = exp.base.project.random_seed + j
        planar = track(
            mesh,
            m["origin"],
            m["r"],
            exp.network,
            steps,
            [DAY] * len(steps),
            params,
            exp.bed,
            seed,
            scour_shear_pa=shear,
            refresh_steps=renewal_steps(exp),
            examples_per_size=4 if j == 0 else 0,
            slot_survey=slot_survey,
            mesh_crs=exp.crs,
        )
        r = Replay(exp, flows, tau, planar.trace)
        yield seed, planar, r
