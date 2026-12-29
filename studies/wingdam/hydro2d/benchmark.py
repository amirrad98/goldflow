"""Independent uniform-flow benchmark for ANUGA. No field data or mesh files required."""

import os
from dataclasses import asdict, dataclass
from math import sqrt

import numpy as np


@dataclass(frozen=True)
class Result:
    algorithm: str
    dx_m: float
    inlet: str
    outlet: str
    start_at_rest: bool
    triangles: int
    gravity_m_s2: float
    cfl: float
    duration_s: float
    steps: int
    max_dt_s: float
    depth_error_m: float
    speed_error_m_s: float
    transverse_speed_m_s: float
    max_domain_depth_error_m: float
    discharge_error_fraction: float
    storage_change_m3: float
    boundary_m3: float
    source_m3: float
    max_budget_residual_m3: float


LENGTH, WIDTH, DEPTH = 64.0, 12.0, 0.8
SLOPE, MANNING = 0.003, 0.035
# No sidewall drag on reflective slip walls. The wide-plane radius is depth.
SPEED = DEPTH ** (2 / 3) * sqrt(SLOPE) / MANNING
DISCHARGE = WIDTH * DEPTH * SPEED


def run(
    dx_m=2,
    algorithm="DE1",
    *,
    inlet="matched",
    outlet="stage",
    start_at_rest=False,
    duration_s=60.0,
    cfl=None,
) -> Result:
    """Solve the flume and return final errors and maximum sampled budget mismatch."""
    import anuga

    if inlet not in ("matched", "source") or outlet not in ("stage", "free"):
        raise ValueError("Unknown boundary treatment")
    if dx_m <= 0 or LENGTH % dx_m or WIDTH % dx_m:
        raise ValueError("Use a mesh spacing dividing both flume dimensions")
    if not np.isfinite(duration_s) or duration_s <= 0:
        raise ValueError("Expected a positive finite duration")
    domain = anuga.rectangular_cross_domain(
        int(LENGTH / dx_m), int(WIDTH / dx_m), len1=LENGTH, len2=WIDTH
    )
    domain.set_store(False)
    domain.set_flow_algorithm(algorithm)
    if cfl is not None:
        domain.set_cfl(cfl)
    domain.set_quantity("elevation", lambda x, y: -SLOPE * x)
    domain.set_quantity("stage", lambda x, y: DEPTH - SLOPE * x)
    domain.set_quantity("friction", MANNING)
    domain.set_quantity("xmomentum", 0.0 if start_at_rest else DEPTH * SPEED)
    domain.set_quantity("ymomentum", 0.0)
    x = domain.centroid_coordinates[:, 0]
    wall = anuga.Reflective_boundary(domain)
    if inlet == "source":
        region = anuga.Region(domain, indices=np.flatnonzero(x < 4.0))
        anuga.Inlet_operator(domain, region, Q=DISCHARGE, velocity=[SPEED, 0.0])
        left = wall
    else:
        left = anuga.Dirichlet_boundary([DEPTH, DEPTH * SPEED, 0.0])
    right = (
        anuga.Transmissive_momentum_set_stage_boundary(domain, DEPTH - SLOPE * LENGTH)
        if outlet == "stage"
        else anuga.Transmissive_boundary(domain)
    )
    domain.set_boundary({"left": left, "right": right, "bottom": wall, "top": wall})

    steps = 0
    max_dt = 0.0
    residual = 0.0
    for t in domain.evolve(yieldstep=duration_s / 3, finaltime=duration_s):
        if t:
            # ANUGA resets interval counters at each yield.
            steps += domain.number_of_steps
            max_dt = max(max_dt, domain.recorded_max_timestep)
        storage = domain.get_water_volume() - LENGTH * WIDTH * DEPTH
        net = domain.get_boundary_flux_integral()
        source = domain.get_fractional_step_volume_integral()
        if not np.isfinite([storage, net, source]).all():
            raise ArithmeticError("Non-finite water volume")
        residual = max(residual, abs(storage - net - source))

    def centroid(name):
        return domain.quantities[name].centroid_values

    depth = centroid("stage") - centroid("elevation")
    if not np.isfinite(depth).all() or np.min(depth) <= 0:
        raise ArithmeticError("Uniform-flow test produced invalid or dry cells")
    core = (x > LENGTH / 4) & (x < 3 * LENGTH / 4)
    mx = centroid("xmomentum")[core]
    my = centroid("ymomentum")[core]
    # All triangles have equal area. Integrate unit flux over the interior strip.
    q = WIDTH * mx.mean()
    return Result(
        algorithm,
        dx_m,
        inlet,
        outlet,
        start_at_rest,
        len(x),
        domain.g,
        domain.get_cfl(),
        t,
        steps,
        max_dt,
        np.max(abs(depth[core] - DEPTH)),
        np.max(abs(mx / depth[core] - SPEED)),
        np.max(abs(my / depth[core])),
        np.max(abs(depth - DEPTH)),
        abs(q / DISCHARGE - 1),
        storage,
        net,
        source,
        residual,
    )


if __name__ == "__main__":
    import csv
    import sys
    from contextlib import redirect_stdout

    os.environ.setdefault("OMP_NUM_THREADS", "1")
    writer = csv.DictWriter(sys.stdout, fieldnames=Result.__annotations__)
    writer.writeheader()
    for args in (
        *({"algorithm": "DE0", "dx_m": dx} for dx in (4, 2, 1)),
        {},
        {"inlet": "source"},
        {"outlet": "free"},
        {"duration_s": 180.0, "start_at_rest": True},
        {"duration_s": 180.0, "start_at_rest": True, "cfl": 0.5},
    ):
        # ANUGA may report an optional MPI import warning to standard output.
        with redirect_stdout(sys.stderr):
            result = run(**args)
        writer.writerow(asdict(result))
