"""An independent end member for travel on an unstructured flow mesh.

A grain follows local depth-averaged current direction when mobile, at a speed
and with rates determined by the existing grain model. No lateral dispersion.
"""

from dataclasses import dataclass, replace

import numpy as np
from shapely import LineString, line_locate_point, points

from goldflow.core.config import SimulationConfig
from goldflow.core.models import State
from goldflow.hydrology.streamlines import DirectionField, Triangles

from . import _advance, _release
from .physics import (
    NU,
    Rates,
    critical_shear,
    grain_rates,
    point_rates,
    restart_rate,
    settling_velocity,
)
from .storage import StorageResult, _Storage


@dataclass
class LinearShear:
    """Sensitivity treatment for crossing a mobility contour inside a triangle.

    Keep direction, depth and water speed constant in a cell. Only stress varies
    linearly. Test pickups at the actual rest point and sample travel rates at
    the midpoint of the available mobile segment. No synthetic roughness is added.
    """

    origin: np.ndarray
    value: np.ndarray
    gradient: np.ndarray
    change_per_m: np.ndarray
    depth: np.ndarray
    speed: np.ndarray
    diameter: np.ndarray
    density: float
    settling: np.ndarray
    threshold: np.ndarray
    nu: float = NU

    @classmethod
    def from_flow(cls, mesh, flow, stress, depth, speed, diameter, density, settling, *, nu=NU):
        corners = mesh.vertex_stress(stress, flow.active)
        # The inward normal to the opposite side divided by 2A is grad(N_i).
        opposite = np.roll(corners, 1, axis=1)
        grad = -np.einsum("ij,ijk->ik", opposite, mesh.normal) / (2 * mesh.area[:, None])
        return cls(
            mesh.v[:, 0],
            corners[:, 0],
            grad,
            np.einsum("ij,ij->i", grad, flow.unit),
            depth,
            speed,
            diameter,
            density,
            settling,
            critical_shear(diameter, density, nu=nu),
            nu,
        )

    def stress_at(self, points, cells):
        return self.value[cells] + np.einsum(
            "ij,ij->i", self.gradient[cells], points - self.origin[cells]
        )

    def exposed(self, points, cells, grain):
        tau = self.stress_at(points, cells)
        # A just-arrested grain must not restart from arithmetic roundoff.
        movable = (tau > self.threshold[grain] * (1 + 1e-10)) & (self.speed[cells] > 0)
        return np.where(movable, tau, 0.0)

    def restart(self, points, cells, grain):
        return restart_rate(self.exposed(points, cells, grain) / self.threshold[grain])

    def segment(self, points, cells, grain, gap):
        tau = self.exposed(points, cells, grain)
        slope = self.change_per_m[cells]
        # A decreasing linear stress crosses the exposed threshold at most once.
        distance = np.divide(
            tau - self.threshold[grain],
            -slope,
            out=np.full_like(tau, np.inf),
            where=(slope < 0) & (tau > 0),
        )
        limit = np.where((distance <= gap) & np.isfinite(distance), distance, np.inf)
        length = np.where((tau > 0) & np.isfinite(gap), np.minimum(gap, limit), 0.0)
        mid = tau + 0.5 * slope * length
        law = grain_rates(
            self.depth[cells],
            self.speed[cells],
            mid,
            self.diameter[grain],
            self.density,
            self.settling[grain],
            nu=self.nu,
        )
        return law, limit


@dataclass
class MeshStep:
    direction: DirectionField
    shear_pa: np.ndarray
    table: Rates
    linear: LinearShear | None = None
    nu: float | None = None


def prepare_step(
    mesh, active, depth, hu, hv, stress, q, particles, *, smooth_stress=False, linear_stress=False
):
    """Use reconstructed direction for path geometry, original solver speed for rates."""
    if smooth_stress and linear_stress:
        raise ValueError("Select one stress reconstruction")
    paths = mesh.project(active, depth, hu, hv, q)
    if smooth_stress:
        stress = mesh.share_stress(stress, paths.active)
    k = paths.active & (np.max(paths.flux, axis=1) > 1e-11)
    speed = np.divide(np.hypot(hu, hv), depth, where=k, out=np.zeros_like(depth, dtype=float))
    tau = np.where(k, stress, 0).astype(float)
    if np.any(tau < 0) or not np.isfinite(tau).all():
        raise ValueError("Invalid cell stress")
    d = np.array(particles.diameters_mm) * 0.001
    nu = particles.kinematic_viscosity_m2_s
    settling = settling_velocity(d, particles.density_kg_m3, particles.shape_factor, nu=nu)
    if particles.settling_m_s is not None:
        settling.fill(particles.settling_m_s)
    table = point_rates(depth, speed, tau, d, particles.density_kg_m3, settling, nu=nu)
    linear = (
        LinearShear.from_flow(
            mesh, paths, stress, depth, speed, d, particles.density_kg_m3, settling, nu=nu
        )
        if linear_stress
        else None
    )
    return MeshStep(paths, tau, table, linear, nu)


class Navigator:
    def __init__(self, mesh: Triangles, n, selected=()):
        self.mesh = mesh
        self.pos = np.full((n, 2), np.nan)
        self.chosen = np.zeros(n, bool)
        self.chosen[list(selected)] = True
        self.logging = bool(np.any(self.chosen))
        self.segments = []

    def set_flow(self, paths, end_time, linear=None):
        self.end_time = end_time
        self.field = paths
        self.linear = linear
        normal_speed = np.einsum("ik,ijk->ij", paths.unit, self.mesh.normal)
        # Ignore a face with only roundoff-level positive flux.
        valid = (paths.flux > 1e-11) & (normal_speed > 0)
        self.inverse = np.divide(1.0, normal_speed, out=np.zeros_like(normal_speed), where=valid)

    def local_shear(self, ids, cells):
        return self.linear.stress_at(self.pos[ids], cells)

    def inject(self, i, rng):
        """Sample entering faces in proportion to inflow, uniform position within a face."""
        cuts = self.field.inlet
        w = -self.field.flux.ravel()[cuts]
        cell, side = np.divmod(rng.choice(cuts, size=len(i), p=w / w.sum()), 3)
        p = self.mesh.v[cell, side]
        self.pos[i] = p + rng.random((len(i), 1)) * (self.mesh.v[cell, (side + 1) % 3] - p)
        return cell

    def path(self, ids, cells):
        """Straight segment to first exiting face in a cell with constant velocity."""
        v = self.mesh.v[cells] - self.pos[ids, None, :]
        inner = np.einsum("ijk,ijk->ij", v, self.mesh.normal[cells])
        inv = self.inverse[cells]
        gaps = np.where(inv > 0, inner * inv, np.inf)
        side = gaps.argmin(axis=1)
        gap = gaps[np.arange(len(ids)), side]
        if np.any(gap < -1e-6):
            raise ArithmeticError("Particle outside triangle")
        nbr = self.mesh.next[cells, side]
        return np.maximum(0, gap), np.where(self.mesh.down[nbr], -1, nbr)

    def limit_restart(self, ids, cells, grain, rate, speed):
        """A reversal at a face must allow actual movement on the outgoing side."""
        k = np.flatnonzero(rate > 0)
        if k.size:
            gap, nxt = self.path(ids[k], cells[k])
            # At an interior edge a continuous shear agrees on both sides.
            # Check that the next triangle also has a usable velocity.
            next_speed = speed[grain[k], nxt] if self.linear is None else self.linear.speed[nxt]
            blocked = (gap < 1e-8) & (nxt >= 0) & (next_speed <= 0)
            rate[k[blocked]] = 0

    def move(self, ids, cells, distance, remaining, dt, state):
        start = self.pos[ids]
        end = start + self.field.unit[cells] * distance[:, None]
        if self.logging:
            k = self.chosen[ids] & (distance > 0)
            if k.any():
                t = self.end_time - remaining[k]
                self.segments.append(
                    np.column_stack((ids[k], t, t + dt[k], start[k], end[k], state[k]))
                )
        self.pos[ids] = end


@dataclass
class PlanarRun:
    trace: StorageResult
    xy: np.ndarray
    cell: np.ndarray
    segments: np.ndarray


def track(
    mesh,
    origin,
    cell_reach,
    network,
    steps,
    durations_s,
    particles,
    bed,
    seed,
    *,
    scour_shear_pa,
    refresh_steps=(),
    examples_per_size=0,
    slot_survey=None,
    mesh_crs=None,
):
    """Follow parcels across faces with the same waiting-time and cover laws as reach runs.

    Source is the upstream cut. Bed texture and event scour use the supplied reach
    assignment. Slots require surveyed polygons in the same metric CRS as the mesh.
    """
    if bed.pockets:
        raise ValueError("Cell tracking would require spatially resolved rock geometry")
    if slot_survey is not None:
        slot_survey.check_domain(mesh, origin, mesh_crs)
    dt = np.asarray(durations_s, float)
    if dt.shape != (len(steps),) or not len(steps) or not np.all(np.isfinite(dt) & (dt > 0)):
        raise ValueError("Supply a positive duration for each flow")
    shear = np.asarray(scour_shear_pa, float)
    if shear.shape != (len(dt), len(network.slope)) or not np.all(
        np.isfinite(shear) & (shear >= 0)
    ):
        raise ValueError("Provide a finite nonnegative scour stress per field and reach")
    if any(not isinstance(v, (int, np.integer)) or not 0 < v < len(dt) for v in refresh_steps):
        raise ValueError("Invalid reworking boundary")
    if list(particles.source_reaches or network.sources) != [0] or particles.initial_offset_m != 0:
        raise ValueError("Cell tracking requires an upstream release")
    motion, sites, inlet = (np.random.default_rng(s) for s in np.random.SeedSequence(seed).spawn(3))
    p, grain, sizes, _, release = _release(network, particles, motion)
    n, nc = len(release), len(mesh.v)
    bins = np.asarray(cell_reach)
    if (
        bins.shape != (nc,)
        or bins.dtype.kind not in "iu"
        or bins.min() < 0
        or bins.max() >= len(network.start)
    ):
        raise ValueError("Require aligned reach indices")
    host = np.broadcast_to(bed.host_d50_m, network.length_m.shape)[bins]
    if bed.texture is not None and len(bed.texture.fractions) != len(network.start):
        raise ValueError("Texture must correspond to the ordered reaches")
    sub = bed.model_copy(update={"host_d50_m": tuple(host)})
    selected = [
        i for j in range(len(sizes)) for i in np.flatnonzero(grain == j)[:examples_per_size]
    ]
    nav = Navigator(mesh, n, selected)
    texture_rng = np.random.default_rng(np.random.SeedSequence(seed, spawn_key=(3,)))
    store = _Storage(
        p,
        sub,
        sites,
        nc,
        survey=slot_survey,
        position=lambda i: nav.pos[i] + origin,
        texture_rng=texture_rng,
        texture_reach=bins,
        nu=particles.kinematic_viscosity_m2_s,
    )
    sim = SimulationConfig(deposition=True, remobilization=True)
    stops = np.zeros(nc, int)
    starts = np.zeros(nc, int)
    xy = np.empty((len(dt), n, 2))
    cells = np.empty((len(dt), n), np.int32)
    history = {}
    now = 0.0
    for k, (step, span) in enumerate(zip(steps, dt)):
        nu = particles.kinematic_viscosity_m2_s if step.nu is None else step.nu
        if nu != store.nu:
            store.change_water(nu, sizes, particles, grain)
        end = now + span
        nav.set_flow(step.direction, end, step.linear)
        store.set_flow(
            step,
            shear[k, bins],
            k in refresh_steps,
            active=step.direction.active,
            local_shear=None if step.linear is None else nav.local_shear,
        )
        new = np.flatnonzero((release < end) & (p.state == State.UNRELEASED))
        if len(new):
            # During the integration p.reach stores a triangle ID.
            p.reach[new] = nav.inject(new, inlet)
        remaining = end - np.maximum(now, release)
        table = step.table
        if bed.contact_factor != 1:
            table = replace(table, stop=table.stop * bed.contact_factor)
        _advance(p, grain, None, None, table, sim, remaining, motion, stops, starts, store, nav)
        xy[k] = nav.pos + origin
        cells[k] = np.where(p.state == State.UNRELEASED, -1, p.reach)
        for name, a in (
            ("states", p.state),
            ("distance_m", p.distance_m),
            ("depositions", p.depositions),
            ("remobilizations", p.remobilizations),
            ("rock", store.rock),
            ("cover_m", store.cover_m),
            ("burials", store.burials),
            ("exposures", store.exposures),
            ("entries", store.entries),
            ("captures", store.captures),
            ("escapes", store.escapes),
        ):
            if name not in history:
                history[name] = np.empty((len(dt), n), a.dtype)
            history[name][k] = a
        now = end
    # Only reporting uses a projected station. Store original map coordinates separately.
    edges = np.r_[0.0, network.length_m.cumsum()]
    station = np.zeros(cells.shape)
    alive = cells >= 0
    line = LineString(np.vstack([network.start, network.end[-1]]))
    positions, idx = np.unique(xy[alive], axis=0, return_inverse=True)
    station[alive] = line_locate_point(line, points(positions))[idx.ravel()]
    station[history["states"] == State.EXITED] = edges[-1]
    reaches = np.minimum(len(network.start) - 1, np.searchsorted(edges, station, side="right") - 1)
    offset = station - edges[reaches]
    p.reach = reaches[-1].copy()
    p.offset_m = offset[-1].copy()
    trace = StorageResult(p, release, dt.cumsum(), reach=reaches, offset_m=offset, **history)
    segments = np.vstack(nav.segments) if nav.segments else np.empty((0, 8))
    segments[:, 3:7] += np.tile(origin, 2)
    return PlanarRun(trace, xy, cells, segments)
