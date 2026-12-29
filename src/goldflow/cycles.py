"""Replay a verified, continuous window of daily flows over an ordered main stem."""

from dataclasses import dataclass, fields
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from pydantic import Field, PositiveFloat, model_validator

from goldflow.core.config import Config, Model, load_config
from goldflow.core.models import DrainageNetwork, HydraulicField, State
from goldflow.hydrology import solve
from goldflow.particles.storage import (
    BedParameters,
    RockPocket,
    StorageResult,
    scour_scale_m,
    shields,
    simulate_storage,
)
from goldflow.particles.texture import ContactTexture, SurfaceClass
from goldflow.terrain import load_dem, read_network

DAY = 86400


class CycleConfig(Model):
    base_config: Path
    daily_file: Path
    viscosity_file: Path | None = None
    station: str = Field(pattern=r"\S")
    start_date: date
    end_date: date
    anchor_date: date
    blocks: int = Field(ge=1, default=1)
    refresh_between_blocks: bool = False
    release_window_s: float = Field(ge=0)
    host_profile: Path
    surface_classes: tuple[SurfaceClass, ...] | None = Field(default=None, min_length=1)
    hydraulic_file: Path | None = None
    open_fraction: float = Field(ge=0, le=1)
    layers: PositiveFloat
    pockets: tuple[RockPocket, ...] = ()
    require_stable_gravel: bool = False
    contact_factor: PositiveFloat = 1
    scour_span_m: float = Field(ge=0, default=0)

    @model_validator(mode="after")
    def dates(self):
        if not self.start_date <= self.anchor_date <= self.end_date:
            raise ValueError("Set anchor_date inside the forcing window")
        if self.release_window_s > ((self.anchor_date - self.start_date).days + 1) * DAY:
            raise ValueError("Complete the cohort release before the persistence snapshot")
        return self


@dataclass
class Experiment:
    config: CycleConfig
    base: Config
    network: DrainageNetwork
    days: pd.DataFrame
    bed: BedParameters
    crs: str | None = None

    @property
    def anchor(self):
        return (self.config.anchor_date - self.config.start_date).days

    @property
    def stations(self):
        return np.r_[0.0, np.cumsum(self.network.length_m)]


def read_days(cfg):
    daily = pd.read_csv(cfg.daily_file, dtype={"station": str}, keep_default_na=False)
    if not {"station", "date", "q_m3_s", "flag"} <= set(daily):
        raise ValueError("Expected station,date,q_m3_s,flag in daily input")
    daily = daily[daily.station == cfg.station].copy()
    daily["date"] = pd.to_datetime(daily.date, format="%Y-%m-%d", errors="raise")
    required = pd.date_range(cfg.start_date, cfg.end_date)
    window = daily[daily.date.between(required[0], required[-1])].sort_values("date")
    if not required.equals(pd.DatetimeIndex(window.date)):
        raise ValueError("Incomplete or duplicate daily records. Never bridge gaps between seasons")
    q = window.q_m3_s.to_numpy(dtype=float)
    if not np.all(np.isfinite(q) & (q >= 0)):
        raise ValueError("Invalid daily discharge")
    window = window.reset_index(drop=True).assign(q_m3_s=q)
    if "nu_m2_s" in window:
        raise ValueError("Use a separate viscosity_file for dated water properties")
    if cfg.viscosity_file:
        v = pd.read_csv(cfg.viscosity_file, keep_default_na=False)
        cols = ["date", "nu_m2_s", "viscosity_evidence"]
        if not set(cols) <= set(v):
            raise ValueError("Daily viscosity requires date,nu_m2_s,viscosity_evidence")
        v["date"] = pd.to_datetime(v.date, format="%Y-%m-%d", errors="raise")
        v = v[v.date.between(required[0], required[-1])].sort_values("date")
        nu = v.nu_m2_s.to_numpy(dtype=float)
        if (
            not required.equals(pd.DatetimeIndex(v.date))
            or not np.all(np.isfinite(nu) & (nu > 0))
            or not v.viscosity_evidence.astype(str).str.strip().ne("").all()
        ):
            raise ValueError("Expected one documented positive viscosity per day")
        window["nu_m2_s"] = nu
        window["viscosity_evidence"] = v.viscosity_evidence.to_numpy()
    return window


def load_experiment(path) -> Experiment:
    path = Path(path).resolve()
    cfg = CycleConfig.model_validate(yaml.safe_load(path.read_text()))
    for key in ("base_config", "daily_file", "host_profile"):
        setattr(cfg, key, (path.parent / getattr(cfg, key)).resolve())
    if cfg.hydraulic_file:
        cfg.hydraulic_file = (path.parent / cfg.hydraulic_file).resolve()
    if cfg.viscosity_file:
        cfg.viscosity_file = (path.parent / cfg.viscosity_file).resolve()
    base = load_config(cfg.base_config)
    if (
        base.project.mode != "real"
        or not base.data.network.enabled
        or base.data.elevation.local_file is None
    ):
        raise ValueError("Daily replay needs an imported DEM and an ordered main stem")
    terrain = load_dem(base.data.elevation.local_file)
    net = read_network(base.data.network.local_file, terrain, base.data.network.crs)
    n = len(net.slope)
    if not np.array_equal(net.downstream, np.r_[np.arange(1, n), -1]):
        raise ValueError("Distance-based replay requires a single ordered main stem")
    days = read_days(cfg)
    host = pd.read_csv(cfg.host_profile)
    if not {"reach", "host_d50_m", "evidence"} <= set(host):
        raise ValueError("Expected reach,host_d50_m,evidence in bed file")
    if (
        not np.array_equal(host.reach, np.arange(n))
        or not host.evidence.fillna("").astype(str).str.strip().ne("").all()
    ):
        raise ValueError("Bed parameters need an evidence note for every ordered reach")
    bed = BedParameters(
        host_d50_m=host.host_d50_m.tolist(),
        texture=ContactTexture.read(host, cfg.surface_classes) if cfg.surface_classes else None,
        open_fraction=cfg.open_fraction,
        layers=cfg.layers,
        pockets=cfg.pockets,
        require_stable_gravel=cfg.require_stable_gravel,
        contact_factor=cfg.contact_factor,
    )
    return Experiment(cfg, base, net, days, bed, terrain.crs)


def hydraulics(exp, solver=None):
    """Compute each distinct daily field once."""
    if solver is None and exp.config.hydraulic_file:
        from goldflow.hydrology.unstructured import import_fields

        fields = import_fields(exp.config.hydraulic_file, exp.network)
        if set(exp.days.q_m3_s) - set(fields):
            raise ValueError("Missing hydraulic field for a recorded discharge")
        return [fields[q] for q in exp.days.q_m3_s]
    if solver is None:
        solver = solve
    cache = {}
    for q in exp.days.q_m3_s.unique():
        cache[q] = solver(exp.network, float(q))
    return [cache[q] for q in exp.days.q_m3_s]


def window_stress(network, raw, span_m):
    """Length-weighted stress around each reach centre, clipped at the ends of the line."""
    if not span_m:
        return raw
    edges = np.r_[0, network.length_m.cumsum()]
    centre = (edges[1:] + edges[:-1])[:, None] / 2
    overlap = np.maximum(
        0.0,
        np.minimum(centre + span_m / 2, edges[1:]) - np.maximum(centre - span_m / 2, edges[:-1]),
    )
    return raw @ (overlap / overlap.sum(axis=1, keepdims=True)).T


@dataclass
class Replay:
    exp: Experiment
    flows: list[HydraulicField]
    shear: np.ndarray
    trace: StorageResult

    def calendar(self):
        days = self.exp.days.rename(columns={"date": "forcing_date"})
        k = np.arange(len(self.trace.times_s))
        out = days.iloc[k % len(days)].reset_index(drop=True)
        out.insert(0, "block", k // len(days) + 1)
        out.insert(0, "day", k + 1)
        return out

    def daily(self):
        frame = self.calendar()
        t, a = self.trace, self.exp.anchor
        mass = t.particles.mass_kg
        state = t.states
        stopped = np.isin(state, [State.DEPOSITED, State.TRAPPED])
        masks = {
            "unreleased": state == State.UNRELEASED,
            "never_moved": stopped & (t.distance_m == 0),
            "moving": np.isin(state, [State.SUSPENDED, State.BEDLOAD]),
            "surface": (state == State.DEPOSITED) & (t.distance_m > 0),
            "buried": stopped & (t.cover_m > 0) & ~t.rock,
            "rock": t.rock,
            "exited": state == State.EXITED,
        }
        if not np.all(sum(x.astype(int) for x in masks.values()) == 1):
            raise ArithmeticError("State categories do not partition the parcels")
        if not np.array_equal(t.depositions - t.remobilizations, stopped):
            raise ArithmeticError("Unbalanced landings or restarts")
        if not np.array_equal(t.burials - t.exposures, t.cover_m > 0):
            raise ArithmeticError("Unbalanced cover events")
        if not np.array_equal(t.captures - t.escapes, t.rock):
            raise ArithmeticError("Unbalanced rock events")
        for name, mask in masks.items():
            frame[name + "_n"] = mask.sum(axis=1)
            frame[name + "_kg"] = mask @ mass
        frame["mass_error_kg"] = mass.sum() - frame.filter(regex="_kg$").sum(axis=1)
        if frame.mass_error_kg.abs().max() > mass.sum() * 1e-10:
            raise ArithmeticError("Mass imbalance")
        for name in (
            "depositions",
            "remobilizations",
            "entries",
            "burials",
            "exposures",
            "captures",
            "escapes",
        ):
            frame[name] = np.diff(getattr(t, name).sum(axis=1), prepend=0)
        # A release onto a stationary bed registers a pair of raw state transitions,
        # but its first pickup is not a second transport episode.
        initial_rest = masks["never_moved"]
        frame["first_pickups"] = np.r_[0, (initial_rest[:-1] & (t.distance_m[1:] > 0)).sum(axis=1)]
        frame["initial_placements"] = np.diff(frame.never_moved_n, prepend=0) + frame.first_pickups
        frame["depositions"] -= frame.initial_placements
        frame["remobilizations"] -= frame.first_pickups
        frame["rest_n"] = (stopped & (t.distance_m > 0)).sum(axis=1)
        if not np.array_equal((frame.depositions - frame.remobilizations).cumsum(), frame.rest_n):
            raise ArithmeticError("Inconsistent post-motion ledger")
        same = [t.persisted(a, k) for k in range(a, len(state))]
        frame["persistent_n"] = pd.array([None] * a + [x.sum() for x in same], dtype="Int64")
        frame["persistent_kg"] = [np.nan] * a + [mass[x].sum() for x in same]
        frame["other_rest_n"] = frame.rest_n - frame.persistent_n
        return frame

    def hydraulic_table(self):
        rows = []
        d = self.exp.bed.host_d50_m
        for k, (f, tau) in enumerate(zip(self.flows, self.shear)):
            theta = shields(tau, d)
            rows.append(
                pd.DataFrame(
                    {
                        "forcing_date": self.exp.days.date.iloc[k],
                        "reach": np.arange(len(tau)),
                        "discharge_m3_s": f.discharge_m3_s,
                        "depth_m": f.depth_m,
                        "velocity_m_s": f.velocity_m_s,
                        "shear_pa": f.shear_pa,
                        "scour_shear_pa": tau,
                        "host_d50_m": d,
                        "theta": theta,
                        "scale_capped": theta > 0.1,
                        "scour_scale_m": scour_scale_m(tau, d),
                    }
                )
            )
        return pd.concat(rows, ignore_index=True)

    def reach_table(self):
        t, a, e = self.trace, self.exp.anchor, self.exp
        net = e.network
        n = len(net.slope)
        data = pd.DataFrame(
            {
                "reach": np.arange(n),
                "x0": net.start[:, 0],
                "y0": net.start[:, 1],
                "x1": net.end[:, 0],
                "y1": net.end[:, 1],
                "from_m": e.stations[:-1],
                "to_m": e.stations[1:],
                "host_d50_m": e.bed.host_d50_m,
                "peak_tau_pa": np.max([f.shear_pa for f in self.flows], axis=0),
            }
        )

        def count(key, day, mask):
            data[key + "_n"] = np.bincount(t.reach[day, mask], minlength=n)
            data[key + "_kg"] = np.bincount(
                t.reach[day, mask], weights=t.particles.mass_kg[mask], minlength=n
            )

        count("anchor", a, t.resting(a))
        for b, day in enumerate(range(len(e.days) - 1, len(t.times_s), len(e.days)), 1):
            count(f"rest_b{b}", day, t.resting(day))
            count(f"same_b{b}", day, t.persisted(a, day))
        return data

    def write(self, dest, *, planar=None):
        dest = Path(dest)
        dest.mkdir(exist_ok=True, parents=True)
        self.daily().to_csv(dest / "daily.csv", index=False)
        self.hydraulic_table().to_csv(dest / "hydraulics.csv", index=False)
        table = self.reach_table()
        if planar is not None:
            if planar.trace is not self.trace:
                raise ValueError("2D locations and particle histories must come from one run")
            table = table.drop(columns="peak_tau_pa")
        table.to_csv(dest / "by_reach.csv", index=False)
        t = self.trace
        snapshots = {f.name: getattr(t, f.name) for f in fields(t) if f.name != "particles"}
        if planar is not None:
            snapshots.update(xy=planar.xy, cell=planar.cell)
            segments = pd.DataFrame(
                planar.segments, columns=["id", "t0_s", "t1_s", "x0", "y0", "x1", "y1", "state"]
            )
            segments["id"] = segments.id.astype(int)
            segments["state"] = segments.state.astype(int)
            segments.insert(1, "diameter_mm", t.particles.diameter_m[segments.id] * 1000)
            segments.sort_values(["id", "t0_s"]).to_csv(dest / "segments.csv", index=False)
        np.savez_compressed(
            dest / "trajectories.npz",
            **snapshots,
            diameter_m=t.particles.diameter_m,
            mass_kg=t.particles.mass_kg,
            source=t.particles.source,
            motion_s=t.particles.motion_s,
        )
        return dest


def renewal_steps(exp):
    """Allow between-block reworking only on the first increasing day of each replay."""
    q = exp.days.q_m3_s.to_numpy()
    rises = np.flatnonzero(np.diff(q, prepend=q[-1]) > 0)
    if exp.config.refresh_between_blocks and rises.size:
        return tuple(np.arange(1, exp.config.blocks) * len(q) + rises[0])
    return ()


def replay(exp, *, flows=None, seed=None, refresh_steps=None, rate_tables=None) -> Replay:
    cfg = exp.config
    p = exp.base.particles.model_copy(update={"release_window_s": cfg.release_window_s})
    if flows is None:
        flows = hydraulics(exp)
    if len(flows) != len(exp.days):
        raise ValueError("Expected one field per day")
    for q, f in zip(exp.days.q_m3_s, flows):
        if not np.allclose(
            f.discharge_m3_s, q * exp.network.discharge_fraction, atol=1e-10, rtol=1e-10
        ):
            raise ValueError("Flow field does not match the daily record")
    tau = window_stress(exp.network, np.array([f.shear_pa for f in flows]), cfg.scour_span_m)
    if refresh_steps is None:
        refresh_steps = renewal_steps(exp)
    t = simulate_storage(
        exp.network,
        list(flows) * cfg.blocks,
        [DAY] * (len(flows) * cfg.blocks),
        p,
        exp.bed,
        exp.base.project.random_seed if seed is None else seed,
        scour_shear_pa=np.tile(tau, (cfg.blocks, 1)),
        refresh_steps=refresh_steps,
        rate_tables=None if rate_tables is None else list(rate_tables) * cfg.blocks,
        viscosities_m2_s=(np.tile(exp.days.nu_m2_s, cfg.blocks) if "nu_m2_s" in exp.days else None),
    )
    return Replay(exp, flows, tau, t)
