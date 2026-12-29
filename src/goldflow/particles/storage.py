"""Flood-driven gravel cover and optional mapped rock slots. All lengths in metres.

A landing samples one site. Its depth in a fixed bed datum and its scour rank
persist until remobilization. Flow changes the overlying cover. See docs/BED_STORAGE.md.
"""

from collections.abc import Sequence
from dataclasses import dataclass, replace

import numpy as np
from pydantic import Field, PositiveFloat, model_validator

from goldflow.core.config import Model, ParticleConfig, SimulationConfig
from goldflow.core.models import DrainageNetwork, HydraulicField, Particle, State
from goldflow.hydrology import RHO, G, validate_network

from . import _advance, _release
from .physics import NU, critical_shear, rates, restart_rate, settling_velocity
from .texture import ContactTexture, PatchSampler


class SlotProperties(Model):
    """Effective opening and force parameters with an explicit evidence statement."""

    opening_fraction: float = Field(gt=0, le=1)
    aperture_m: PositiveFloat
    depth_m: PositiveFloat
    shear_fraction: float = Field(ge=0, le=1)
    mantle_m: float = Field(ge=0)
    evidence: str = Field(pattern=r"\S")
    pivot_deg: float | None = Field(default=None, gt=0, lt=90)
    reference_pivot_deg: float | None = Field(default=None, gt=0, lt=90)
    lift_drag_ratio: float = Field(default=0, ge=0)

    @model_validator(mode="after")
    def angles(self):
        if (self.pivot_deg is None) != (self.reference_pivot_deg is None):
            raise ValueError("Provide both slot and exposed pivot angles or neither")
        if self.pivot_deg is not None and self.pivot_deg < self.reference_pivot_deg:
            raise ValueError("A retaining lip must not lower the exposed pivot threshold")
        if self.lift_drag_ratio and self.pivot_deg is None:
            raise ValueError("Lift correction requires paired pivot angles")
        return self

    @property
    def resistance(self):
        """Threshold ratio from F_drag cot(phi) + F_lift = submerged weight.

        Assume a common lift/drag ratio and the same effective drag law at
        the two orientations. With zero lift this is tan(slot)/tan(reference).
        """
        if self.pivot_deg is None:
            return 1.0
        exposed, slot = np.deg2rad([self.reference_pivot_deg, self.pivot_deg])
        lift = self.lift_drag_ratio
        return float((1 / np.tan(exposed) + lift) / (1 / np.tan(slot) + lift))


class RockPocket(SlotProperties):
    """One effective slot geometry assigned to a reach."""

    reach: int = Field(ge=0)


class BedParameters(Model):
    host_d50_m: PositiveFloat | tuple[PositiveFloat, ...]
    open_fraction: float = Field(ge=0, le=1)
    layers: PositiveFloat
    pockets: tuple[RockPocket, ...] = ()
    exchange: bool = True
    require_stable_gravel: bool = False
    contact_factor: PositiveFloat = 1
    texture: ContactTexture | None = None

    @model_validator(mode="after")
    def unique(self):
        if isinstance(self.host_d50_m, tuple) and not self.host_d50_m:
            raise ValueError("A bed model needs at least one host size")
        if len({p.reach for p in self.pockets}) != len(self.pockets):
            raise ValueError("Use one effective rock geometry per reach")
        if not self.exchange and self.open_fraction:
            raise ValueError("Disable pore openings for a fixed bed")
        return self


def shields(shear_pa, host_d50_m):
    return np.asarray(shear_pa) / ((2650.0 - RHO) * G * np.asarray(host_d50_m))


def scour_scale_m(shear_pa, host_d50_m):
    """Peak scour scale after Haschenburger, with bounded low/high extrapolations."""
    theta = shields(shear_pa, host_d50_m)
    gate = np.clip((theta - 0.031) / 0.004, 0, 1)
    return gate * np.exp(1.52 * np.minimum(theta, 0.10) / 0.045) / 333.0


def pore_fraction(d, host_d50_m):
    """Available centre area in a unit equilateral triangle of touching host spheres."""
    ratio = np.asarray(d) / host_d50_m
    # Exclude three sectors expanded by the passing grain's radius. Correct overlap
    # by adding the three half lenses inside the triangle. At the throat area is zero.
    r = np.minimum(0.5 * (1 + ratio), 1 / np.sqrt(3))
    lens = 2 * r**2 * np.arccos(0.5 / r) - 0.5 * np.sqrt(4 * r**2 - 1)
    area = 1 - (np.pi * r**2 / 2 - 1.5 * lens) / (np.sqrt(3) / 4)
    return np.where(ratio >= 2 / np.sqrt(3) - 1, 0.0, np.maximum(area, 0))


@dataclass
class StorageResult:
    """End-of-interval arrays indexed by time, then permanent parcel ID."""

    particles: Particle
    release_s: np.ndarray
    times_s: np.ndarray
    states: np.ndarray
    reach: np.ndarray
    offset_m: np.ndarray
    distance_m: np.ndarray
    cover_m: np.ndarray
    rock: np.ndarray
    depositions: np.ndarray
    remobilizations: np.ndarray
    burials: np.ndarray
    exposures: np.ndarray
    entries: np.ndarray
    captures: np.ndarray
    escapes: np.ndarray

    def resting(self, k):
        """Resting after motion. Never-moved source material is excluded."""
        return (self.distance_m[k] > 0) & np.isin(self.states[k], [State.DEPOSITED, State.TRAPPED])

    def persisted(self, start, end):
        """Continuous residence since a snapshot, including checks for intra-step motion."""
        n = len(self.times_s)
        if not (-n <= start < n and -n <= end < n and start % n <= end % n):
            raise ValueError("Expected ordered observation indices")
        return (
            self.resting(start)
            & self.resting(end)
            & (self.reach[start] == self.reach[end])
            & (self.remobilizations[start] == self.remobilizations[end])
        )


class _Storage:
    def __init__(
        self,
        p,
        bed,
        rng,
        n_reaches,
        *,
        survey=None,
        position=None,
        texture_rng=None,
        texture_reach=None,
        nu=NU,
    ):
        self.p, self.bed, self.rng = p, bed, rng
        self.nu = nu
        self.critical = critical_shear(p.diameter_m, p.density_kg_m3, nu=nu)
        self.host = np.asarray(bed.host_d50_m)
        if self.host.ndim and self.host.shape != (n_reaches,):
            raise ValueError("Specify a single host size or one value per reach")
        self.host = np.broadcast_to(self.host, (n_reaches,))
        self.step = bed.layers * np.sqrt(2 / 3) * self.host
        self.texture = None
        if bed.texture is not None:
            if texture_rng is None:
                raise ValueError("A mixture needs an independent patch random stream")
            self.texture = PatchSampler(bed.texture, n_reaches, texture_reach)
            self.texture_rng = texture_rng
        self.survey = survey
        self.position = position
        if survey is None:
            count = n_reaches
            properties = ((slot.reach, slot) for slot in bed.pockets)
        else:
            if bed.pockets or position is None:
                raise ValueError("Mapped slots require positions and no reach-only pockets")
            # Zero denotes a landing outside the mapped footprints.
            count = len(survey.properties) + 1
            properties = enumerate(survey.properties, 1)
            self.patch = np.zeros(len(p.reach), int)
        self.opening = np.zeros(count)
        self.aperture = np.ones(count)
        self.depth = np.zeros(count)
        self.transmission = np.ones(count)
        self.resistance = np.ones(count)
        self.mantle = np.zeros(count)
        for j, slot in properties:
            if j >= count:
                raise ValueError("Rock pocket reach outside the network")
            self.opening[j] = slot.opening_fraction
            self.aperture[j] = slot.aperture_m
            self.depth[j] = slot.depth_m
            self.transmission[j] = slot.shear_fraction
            self.resistance[j] = slot.resistance
            self.mantle[j] = slot.mantle_m

        n = len(p.reach)
        self.rock = np.zeros(n, bool)
        self.rank = np.zeros(n)
        self.datum = np.zeros(n)
        self.cover_m = np.zeros(n)
        self.entries = np.zeros(n, np.int32)
        self.burials = np.zeros(n, np.int32)
        self.exposures = np.zeros(n, np.int32)
        self.captures = np.zeros(n, np.int32)
        self.escapes = np.zeros(n, np.int32)

    def _update(self, i, scour):
        # A slot's datum is the rim. Grain shelter inside it is a separate force condition.
        before = self.cover_m[i] > 0
        self.cover_m[i] = np.maximum(0, self.datum[i] - scour)
        after = self.cover_m[i] > 0
        self.burials[i] += ~before & after
        self.exposures[i] += before & ~after
        self.p.state[i] = np.where(self.rock[i] | after, State.TRAPPED, State.DEPOSITED)

    def change_water(self, nu, sizes, config, grain):
        """Keep exposed, sheltered and transported grain properties consistent."""
        fall = settling_velocity(sizes, config.density_kg_m3, config.shape_factor, nu=nu)
        if config.settling_m_s is not None:
            fall.fill(config.settling_m_s)
        self.p.settling_m_s[:] = fall[grain]
        self.critical = critical_shear(sizes, config.density_kg_m3, nu=nu)[grain]
        self.nu = nu
        return fall

    def set_flow(self, field, scour_shear, renew, *, active=None, local_shear=None):
        # Optional cell mask distinguishes a dry or disconnected site from
        # submerged gravel with low stress, where returning cover is possible.
        self.active = active
        self.tau = field.shear_pa
        self.local_shear = local_shear
        self.scale = (
            scour_scale_m(scour_shear, self.bed.host_d50_m)
            if self.bed.exchange
            else np.zeros_like(self.tau)
        )
        i = np.flatnonzero((self.p.state == State.DEPOSITED) | (self.p.state == State.TRAPPED))
        if renew:
            # Draw latent susceptibility for the new event. A dry site only
            # responds on reconnection. Keep the grain's absolute bed level.
            self.rank[i] = self.rng.exponential(size=len(i))
        if active is not None:
            i = i[active[self.p.reach[i]]]
        self._update(i, self.rank[i] * self.scale[self.p.reach[i]])

    def restart(self, i, exposed_rate):
        rate = np.where(self.cover_m[i] > 0, 0.0, exposed_rate)
        slot = self.rock[i] & (rate > 0)
        j = i[slot]
        if len(j):
            r = self.p.reach[j]
            patch = r if self.survey is None else self.patch[j]
            tau = self.tau[r] if self.local_shear is None else self.local_shear(j, r)
            rate[slot] = restart_rate(
                tau * self.transmission[patch] / (self.critical[j] * self.resistance[patch])
            )
        return rate

    def leave(self, i):
        self.escapes[i] += self.rock[i]
        self.rock[i] = False
        self.datum[i] = self.rank[i] = self.cover_m[i] = 0.0

    def land(self, i):
        p = self.p
        p.state[i] = State.DEPOSITED
        # Emplacement at a stationary source is not a sampled transport event.
        i = i[p.distance_m[i] > 0]
        if self.active is not None:
            # A grain stranded by a retreating wet edge rests at the surface.
            # No pore contact or mobile-bed draw occurs on the dry patch.
            i = i[self.active[p.reach[i]]]
        if not len(i):
            return
        r, d = p.reach[i], p.diameter_m[i]
        patch = r
        if self.survey is not None:
            patch = self.survey.lookup(self.position(i))
            self.patch[i] = patch
        self.rank[i] = self.rng.exponential(size=len(i))
        scour = self.rank[i] * self.scale[r]
        # Uniform transverse position over an opening. The centre must clear both lips.
        x = self.rng.random(len(i))
        mantle, opening = self.mantle[patch], self.opening[patch]
        exposed = (scour >= mantle) & (x < opening)
        rock = exposed & (d <= self.depth[patch]) & (x < opening * (1 - d / self.aperture[patch]))
        host, step = self.host[r], self.step[r]
        if self.texture is not None:
            patch_size = self.texture.sample(r, self.texture_rng.random(len(i)))
            # A closed surface blocks pore entry without changing ambient scour.
            host = np.where(patch_size > 0, patch_size, host)
            step = self.bed.layers * np.sqrt(2 / 3) * patch_size
        access = self.bed.open_fraction * pore_fraction(d, host)
        if self.texture is not None:
            access = np.where(step > 0, access, 0)
        if self.bed.require_stable_gravel:
            # Limiting case with no accessible voids when the local armour is moving.
            tau = self.tau[r] if self.local_shear is None else self.local_shear(i, r)
            access = np.where(shields(tau, host) < 0.035, access, 0)
        # Do not let an assumed pore extend beneath a buried rock rim.
        room = (x >= opening) | (scour + step <= mantle)
        pore = room & (self.rng.random(len(i)) < access)
        self.rock[i] = rock
        self.captures[i] += rock
        self.entries[i] += pore
        # No double-counting of an opening as a pore. A rejected rim contact sits
        # on rock. An alluvial stop lies on or below its current scoured surface.
        self.datum[i] = np.where(exposed, mantle, scour + step * pore)
        self._update(i, scour)


def simulate_storage(
    network: DrainageNetwork,
    fields: Sequence[HydraulicField],
    durations_s: Sequence[float],
    particles: ParticleConfig,
    bed: BedParameters,
    seed: int,
    *,
    scour_shear_pa=None,
    refresh_steps=(),
    rate_tables=None,
    viscosities_m2_s=None,
) -> StorageResult:
    """Carry a single cohort through piecewise-constant flows without resetting parcels.

    Release, travel, stop, restart and outlet times are handled inside each interval.
    The legacy reach trap score is deliberately bypassed throughout this solver.
    Optional 'refresh_steps' redraw local scour ranks at the start of named events.
    """
    validate_network(network)
    if rate_tables is not None and len(rate_tables) != len(fields):
        raise ValueError("Expected one rate table per field")
    network = replace(network, trap=np.zeros_like(network.slope))
    dt = np.asarray(durations_s, dtype=float)
    if not len(fields) or dt.shape != (len(fields),) or not np.all(np.isfinite(dt) & (dt > 0)):
        raise ValueError("Specify one finite positive duration per field")
    if any(not isinstance(v, (int, np.integer)) or not 0 < v < len(dt) for v in refresh_steps):
        raise ValueError("Invalid reworking boundary")
    if viscosities_m2_s is not None:
        if rate_tables is not None:
            raise ValueError("Cannot combine precomputed rates and a variable viscosity")
        viscosities_m2_s = np.asarray(viscosities_m2_s, dtype=float)
        if viscosities_m2_s.shape != dt.shape or not np.all(
            np.isfinite(viscosities_m2_s) & (viscosities_m2_s > 0)
        ):
            raise ValueError("Provide one finite positive viscosity per interval")
    shear = np.asarray(
        scour_shear_pa if scour_shear_pa is not None else [f.shear_pa for f in fields]
    )
    if shear.shape != (len(fields), len(network.slope)) or not np.all(
        np.isfinite(shear) & (shear >= 0)
    ):
        raise ValueError("Provide a finite nonnegative scour stress per field and reach")
    motion, sites = (np.random.default_rng(s) for s in np.random.SeedSequence(seed).spawn(2))
    p, grain, sizes, w, release = _release(network, particles, motion)
    texture_rng = np.random.default_rng(np.random.SeedSequence(seed, spawn_key=(3,)))
    nu = particles.kinematic_viscosity_m2_s
    storage = _Storage(p, bed, sites, len(network.slope), texture_rng=texture_rng, nu=nu)
    history = {}
    lengths = network.length_m
    starts = np.zeros(len(lengths), int)
    stops = np.zeros_like(starts)
    sim = SimulationConfig(deposition=True, remobilization=True)
    t = 0.0
    for k, field in enumerate(fields):
        if viscosities_m2_s is not None and viscosities_m2_s[k] != nu:
            nu = viscosities_m2_s[k]
            w = storage.change_water(nu, sizes, particles, grain)
        if rate_tables is None:
            table = rates(network, field, sizes, particles.density_kg_m3, w, nu=nu)
        else:
            table = rate_tables[k]
            shape = (len(sizes), len(lengths))
            if any(
                ar.shape != shape or not np.all(np.isfinite(ar) & (ar >= 0))
                for ar in (table.speed, table.stop, table.restart, table.uncover)
            ) or (
                table.mode.shape != shape
                or not np.isin(table.mode, [State.BEDLOAD, State.SUSPENDED]).all()
            ):
                raise ValueError("Expected finite grain × reach rates and valid motion states")
        if bed.contact_factor != 1:
            table = replace(table, stop=bed.contact_factor * table.stop)
        storage.set_flow(field, shear[k], k in refresh_steps, active=field.depth_m > 0)
        remaining = t + dt[k] - np.maximum(t, release)
        _advance(p, grain, network, lengths, table, sim, remaining, motion, stops, starts, storage)
        t += dt[k]
        row = {
            "states": p.state,
            "reach": p.reach,
            "offset_m": p.offset_m,
            "distance_m": p.distance_m,
            "depositions": p.depositions,
            "remobilizations": p.remobilizations,
            "rock": storage.rock,
            "cover_m": storage.cover_m,
            "burials": storage.burials,
            "exposures": storage.exposures,
            "entries": storage.entries,
            "captures": storage.captures,
            "escapes": storage.escapes,
        }
        if not history:
            history = {name: np.empty((len(dt), len(a)), a.dtype) for name, a in row.items()}
        for name, a in row.items():
            history[name][k] = a
    return StorageResult(p, release, dt.cumsum(), **history)
