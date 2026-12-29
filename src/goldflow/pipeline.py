"""Orchestrate the numerical experiment without depending on Streamlit."""

from dataclasses import dataclass, replace
from pathlib import Path

import pandas as pd

from goldflow import analysis, data, geology, geophysics, hydrology, particles, terrain
from goldflow.core.config import Config
from goldflow.core.models import (
    AccumulationMap,
    DatasetMetadata,
    DrainageNetwork,
    FlowSolver,
    GeologicalModel,
    GeophysicalSurvey,
    HydraulicField,
    SimulationResult,
    TerrainModel,
)


@dataclass
class Scenario:
    field: HydraulicField
    result: SimulationResult
    accumulation: AccumulationMap


@dataclass
class Experiment:
    config: Config
    terrain: TerrainModel
    network: DrainageNetwork
    geology: GeologicalModel
    survey: GeophysicalSurvey | None
    metadata: dict[str, DatasetMetadata]
    runs: dict[str, Scenario]
    summary: pd.DataFrame
    sorting: pd.DataFrame
    samples: pd.DataFrame | None


def run(
    config: Config, cache: Path = Path("data/raw"), solver: FlowSolver = hydrology.solve
) -> Experiment:
    cfg = Config.model_validate(config.model_dump())
    synthetic = cfg.project.mode == "synthetic"
    if synthetic:
        grid, net = terrain.synthetic()
        dem = DatasetMetadata(
            "goldflow.terrain.synthetic",
            "generated fixture",
            "m",
            grid.resolution_m,
            "synthetic",
            ["Analytic valley with prescribed network"],
        )
    else:
        path, area, dem = data.acquire(cfg.study_area, cfg.data.elevation, cache)
        grid = terrain.load_dem(path, area, cfg.data.elevation.resolution_m)
        layer = cfg.data.network
        net = (
            terrain.read_network(layer.local_file, grid, layer.crs)
            if layer.enabled
            else terrain.drainage(grid)
        )
        dem.history.append(f"Processed grid {grid.resolution_m:g} m, {grid.crs}")
    meta = {"elevation": dem}
    source = cfg.data.network
    if source.enabled:
        meta["network"] = DatasetMetadata(
            str(source.local_file),
            source.licence,
            "SI",
            None,
            "user supplied",
            [f"Aligned with {grid.crs}"],
        )
    else:
        meta["network"] = DatasetMetadata(
            "designed reaches" if synthetic else "elevation",
            dem.licence,
            "SI",
            None,
            "synthetic" if synthetic else "estimated",
            [] if synthetic else ["Dominant D8 path, provisional geometry and resistance"],
        )
    rock = geology.build(grid, net, cfg.data, synthetic)
    survey = geophysics.build(grid, net, cfg.data.geophysics, synthetic)
    for name, units, present in [
        ("boreholes", "m, g/t", bool(rock.holes)),
        ("geology", "m", bool(rock.boundaries)),
        ("geophysics", survey.units if survey is not None else "", survey is not None),
    ]:
        layer = getattr(cfg.data, name)
        if present:
            meta[name] = DatasetMetadata(
                "generated" if synthetic else str(layer.local_file),
                "generated fixture" if synthetic else layer.licence,
                units,
                None,
                "synthetic" if synthetic else "user supplied",
                [f"Aligned with {grid.crs}"],
            )
    if rock.bedrock_m is not None:
        meta["bedrock"] = DatasetMetadata(
            "boreholes",
            meta["boreholes"].licence,
            "m",
            grid.resolution_m,
            "interpolated",
            ["IDW using confirmed contacts only"],
        )
    h = cfg.hydrology
    net = replace(net, manning_n=net.manning_n * h.roughness_multiplier)
    runs = {}
    summary = []
    sorting = []
    for name in h.scenarios:
        q = h.discharge_m3_s[name]
        field = solver(net, q)
        result = particles.simulate(
            net, field, cfg.particles, cfg.simulation, cfg.project.random_seed
        )
        runs[name] = Scenario(field, result, analysis.accumulate(net, result, grid.crs))
        summary.append(dict(scenario=name, discharge_m3_s=q, **analysis.summarize(result)))
        sorting.append(analysis.sizes(result).assign(scenario=name))

    def trial(q: float, scale: float, seed: int):
        modified = replace(net, manning_n=net.manning_n * scale)
        return particles.simulate(
            modified, solver(modified, q), cfg.particles, cfg.simulation, seed
        )

    samples = analysis.ensemble(cfg, trial) if cfg.analysis.uncertainty else None
    return Experiment(
        cfg,
        grid,
        net,
        rock,
        survey,
        meta,
        runs,
        pd.DataFrame(summary),
        pd.concat(sorting, ignore_index=True),
        samples,
    )
