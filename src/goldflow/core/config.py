"""Strict, location-independent inputs. Relative files resolve against the YAML directory."""

import math
from pathlib import Path
from typing import Annotated, Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field, PositiveFloat, model_validator


class Model(BaseModel):
    model_config = ConfigDict(extra="forbid", allow_inf_nan=False)


class Project(Model):
    name: str = Field(default="goldflow", pattern=r"^[A-Za-z0-9][A-Za-z0-9_-]*$")
    mode: Literal["synthetic", "real"]
    random_seed: int = Field(default=42, ge=0)


class Area(Model):
    name: str | None = None
    bounding_box: tuple[float, float, float, float] | None = None
    polygon_file: Path | None = None
    center_coordinates: tuple[float, float] | None = None
    radius_m: PositiveFloat | None = None
    target_crs: str = "auto"

    @model_validator(mode="after")
    def check(self):
        if (
            sum(
                i is not None
                for i in (self.bounding_box, self.polygon_file, self.center_coordinates)
            )
            > 1
        ):
            raise ValueError("Choose only one AOI")
        if (self.center_coordinates is None) != (self.radius_m is None):
            raise ValueError("Provide both center_coordinates and radius_m")
        if self.bounding_box:
            w, s, e, n = self.bounding_box
            if not (-180 <= w < e <= 180 and -90 <= s < n <= 90):
                raise ValueError("Expected WGS84 west, south, east, north")
        if self.center_coordinates:
            x, y = self.center_coordinates
            if not (-180 <= x <= 180 and -90 <= y <= 90):
                raise ValueError("Expected WGS84 longitude, latitude")
        return self


class Elevation(Model):
    provider: str = "auto"
    local_file: Path | None = None
    licence: str = "unspecified"
    resolution_m: PositiveFloat | None = None


class Layer(Model):
    enabled: bool = False
    local_file: Path | None = None
    licence: str = "unspecified"
    crs: str | None = None


class SurveyLayer(Layer):
    kind: str = "resistivity"
    units: str = "ohm m"


class Data(Model):
    elevation: Elevation = Elevation()
    geology: Layer = Layer()
    boreholes: Layer = Layer()
    network: Layer = Layer()
    geophysics: SurveyLayer = SurveyLayer()


class Hydrology(Model):
    model: Literal["reach_based"] = "reach_based"
    scenarios: list[str] = Field(default=["normal", "high_flow", "flood"], min_length=1)
    discharge_source: Literal["configured"] = "configured"
    discharge_m3_s: dict[str, Annotated[float, Field(ge=0)]] = {
        "low_flow": 0.5,
        "normal": 3,
        "high_flow": 10,
        "flood": 30,
    }
    roughness_multiplier: PositiveFloat = 1.0

    @model_validator(mode="after")
    def check(self):
        import re

        if len({s.casefold() for s in self.scenarios}) != len(self.scenarios) or any(
            not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]*", s) or s not in self.discharge_m3_s
            for s in self.scenarios
        ):
            raise ValueError("Require unique scenario names with configured discharge")
        return self


class ParticleConfig(Model):
    count: int = Field(default=2000, ge=1)
    density_kg_m3: float = Field(default=19320, gt=1000)
    kinematic_viscosity_m2_s: PositiveFloat = 1e-6
    diameters_mm: list[PositiveFloat] = Field(default=[0.05, 0.1, 0.5, 1.0, 3.0], min_length=1)
    shape_factor: float = Field(default=0.8, gt=0, le=1)
    representative_mass_kg: PositiveFloat | None = 0.001
    settling_m_s: PositiveFloat | None = None
    source_model: Literal["configured"] = "configured"
    source_reaches: list[Annotated[int, Field(ge=0)]] | None = Field(default=None, min_length=1)
    initial_offset_m: float = Field(default=0.0, ge=0)
    release_window_s: float = Field(default=20.0, ge=0)


class SimulationConfig(Model):
    duration_seconds: PositiveFloat = 600
    timestep_seconds: PositiveFloat = 1
    deposition: bool = True
    remobilization: bool = True
    frames: int = Field(default=100, ge=2)

    @model_validator(mode="after")
    def check(self):
        if self.timestep_seconds > self.duration_seconds or not math.isfinite(
            self.duration_seconds / self.timestep_seconds
        ):
            raise ValueError("Check timestep against duration")
        return self


class Analysis(Model):
    accumulation_map: Literal[True] = True
    uncertainty: bool = False
    samples: int = Field(default=5, ge=2)
    relative_spread: float = Field(default=0.2, ge=0, lt=1)


class Visualization(Model):
    enabled: bool = True
    animate_particles: bool = True


class Config(Model):
    project: Project
    study_area: Area = Area()
    data: Data = Data()
    hydrology: Hydrology = Hydrology()
    particles: ParticleConfig = ParticleConfig()
    simulation: SimulationConfig = SimulationConfig()
    analysis: Analysis = Analysis()
    visualization: Visualization = Visualization()

    @model_validator(mode="after")
    def mode_check(self):
        a = self.study_area
        area = any(i is not None for i in (a.bounding_box, a.polygon_file, a.center_coordinates))
        elev = self.data.elevation
        if self.data.network.enabled and not self.data.network.local_file:
            raise ValueError("Provide a network CSV when enabling network import")
        survey = self.data.geophysics
        if (
            self.project.mode == "synthetic"
            and survey.enabled
            and (survey.kind, survey.units) != ("resistivity", "ohm m")
        ):
            raise ValueError("The synthetic survey fixture supplies only resistivity in ohm m")
        if self.project.mode == "real":
            if not area and not elev.local_file:
                raise ValueError("Real mode requires an AOI or local elevation")
            if elev.provider == "local" and not elev.local_file:
                raise ValueError("Local elevation requires local_file")
            if elev.provider == "synthetic":
                raise ValueError("Real mode cannot use synthetic data")
        elif (
            area
            or elev.local_file
            or elev.provider != "auto"
            or any(
                x.local_file
                for x in (
                    self.data.geology,
                    self.data.boreholes,
                    self.data.geophysics,
                    self.data.network,
                )
            )
        ):
            raise ValueError("Use real mode for geographic or file inputs")
        return self


def load_config(path: str | Path) -> Config:
    path = Path(path).resolve()
    cfg = Config.model_validate(yaml.safe_load(path.read_text()))
    for obj, attr in [(cfg.study_area, "polygon_file")] + [
        (x, "local_file")
        for x in (
            cfg.data.network,
            cfg.data.elevation,
            cfg.data.geology,
            cfg.data.boreholes,
            cfg.data.geophysics,
        )
    ]:
        f = getattr(obj, attr)
        if f:
            setattr(obj, attr, (path.parent / f.expanduser()).resolve())
    return cfg
