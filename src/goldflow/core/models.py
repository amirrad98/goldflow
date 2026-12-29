"""Shared SI contracts. Array fields sharing a dimension are aligned by index."""

from dataclasses import dataclass, field
from enum import IntEnum
from typing import Protocol

import numpy as np
import pandas as pd
from shapely.geometry.base import BaseGeometry


@dataclass
class StudyArea:
    geometry: BaseGeometry
    crs: str
    name: str | None = None


@dataclass
class DatasetMetadata:
    source: str
    licence: str
    units: str
    resolution_m: float | None
    provenance: str
    history: list[str] = field(default_factory=list)


@dataclass
class TerrainModel:
    x: np.ndarray  # ascending cell centres
    y: np.ndarray  # descending cell centres
    elevation: np.ndarray  # (ny,nx) with NaN outside valid terrain
    crs: str
    resolution_m: float


@dataclass
class DrainageNetwork:
    start: np.ndarray  # (n,2) XY, upstream end of each straight reach
    end: np.ndarray
    downstream: np.ndarray  # (n,) integer next reach or -1
    slope: np.ndarray  # positive energy gradient
    width_m: np.ndarray
    manning_n: np.ndarray
    discharge_fraction: np.ndarray  # fraction of outlet flow
    trap: np.ndarray  # [0,1] relative trap potential

    @property
    def length_m(self):
        return np.linalg.norm(self.end - self.start, axis=1)

    @property
    def sources(self):
        return np.setdiff1d(np.arange(len(self.start)), self.downstream)


@dataclass
class GeologicalInterval:
    top_m: float
    bottom_m: float
    lithology: str
    assay_g_t: float | None = None


@dataclass
class Borehole:
    id: str
    x: float
    y: float
    elevation_m: float
    depth_m: float
    intervals: list[GeologicalInterval]
    dip_deg: float = -90.0
    azimuth_deg: float = 0.0


@dataclass
class GeologicalModel:
    bedrock_m: np.ndarray | None
    holes: list[Borehole]  # includes sediment intervals
    uncertainty_m: np.ndarray | None  # None when unquantified
    boundaries: list[dict] = field(default_factory=list)


@dataclass
class GeophysicalSurvey:
    kind: str
    units: str
    points: pd.DataFrame  # x,y,value and optional distance_m, elevation_m, profile
    crs: str
    provenance: str


@dataclass
class HydraulicField:
    depth_m: np.ndarray
    velocity_m_s: np.ndarray  # downstream scalar
    discharge_m3_s: np.ndarray
    shear_pa: np.ndarray
    radius_m: np.ndarray
    direction: np.ndarray  # (n,2) unit vector


class FlowSolver(Protocol):
    def __call__(self, network: DrainageNetwork, discharge_m3_s: float) -> HydraulicField: ...


class State(IntEnum):
    UNRELEASED = 0
    SUSPENDED = 1
    BEDLOAD = 2
    DEPOSITED = 3
    TRAPPED = 4
    EXITED = 5


@dataclass
class Particle:
    """Structure of arrays, one entry per parcel. Offset measured from reach start."""

    reach: np.ndarray
    offset_m: np.ndarray
    mass_kg: np.ndarray
    density_kg_m3: np.ndarray
    diameter_m: np.ndarray
    shape_factor: np.ndarray
    settling_m_s: np.ndarray
    state: np.ndarray
    source: np.ndarray
    distance_m: np.ndarray
    motion_s: np.ndarray
    depositions: np.ndarray
    remobilizations: np.ndarray


@dataclass
class SimulationResult:
    particles: Particle
    times_s: np.ndarray  # (frames,)
    xy: np.ndarray  # (frames, particles, 2)
    states: np.ndarray  # (frames, particles)
    deposited_mass_kg: float  # final deposited + trapped
    exited_mass_kg: float
    diagnostics: dict
    deposition_counts: np.ndarray  # total events by reach
    remobilization_counts: np.ndarray


@dataclass
class AccumulationMap:
    reaches: pd.DataFrame  # reach,x,y,mass_kg,relative,count,...
    crs: str
