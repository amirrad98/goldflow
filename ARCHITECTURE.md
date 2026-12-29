# GoldFlow architecture

## Source-only results website

`goldflow.results` separates completed display payloads from the viewer code. A standard-library build compiles the five canonical HTML/JavaScript templates into a portable website, without reading any result directory. The browser accepts a local output folder or a versioned manifest with gzip JSON payloads, parses data without evaluating imported report scripts, and renders the canonical template in a sandboxed frame. Companion reports and exports remain separate local files. Existing scientific generators retain their standalone HTML output.

The optional `goldflow results pack` command extracts the exact display payloads from completed HTML reports. It does not rerun models or read raw numerical archives. See [the results contract](docs/RESULTS.md) and [pipeline map](docs/PIPELINES.md). Full-precision simulation records remain necessary for independent analysis and scientific reproduction.

## Survey inputs and model comparisons in 0.3

The [survey study](studies/wingdam/survey_update/README.md) keeps all site coordinates, source records, dates, interpretation choices and solver settings outside the library. It can rerun the 0.2 model and use its prepared water fields. The new interfaces are optional.

| Boundary | Contract |
|---|---|
| `terrain.footprint.triangle_means` | For projected triangles, an affine pixel transform and aligned 2D rasters, return per-triangle means weighted by horizontal intersection area. Reject incomplete coverage or missing values with positive overlap. This converts a raster to piecewise constant bed values. |
| `CycleConfig.surface_classes` | Sequence of [surface classes](src/goldflow/particles/texture.py) with a unique fraction column and optional diameter limits in metres. Both limits omitted means no pore entry on that fraction. The host table still provides a reach-scale diameter for scour. |
| `ContactTexture`, `PatchSampler` | Validate complete unit sums and map cells to host-profile rows. At an eligible wet landing, draw the class and within-class quantile once. Existing experiments without classes retain their single diameter. |
| `CycleConfig.viscosity_file` | One dated positive `nu_m2_s` and `viscosity_evidence` per forcing day in chronological order. Prepared water geometry may be reused for equal discharge. Particle rates, settling and critical stresses follow the viscosity for that day. |
| [Study scenarios](studies/wingdam/survey_update/paired.py) | One design selects a dated hydrograph, terrain and contact profile. Outputs are keyed by design, routing method, release seed and parcel ID. The manifest hashes the fields and profile. [Verification](studies/wingdam/survey_update/verify.py) recomputes hashes, ledgers and mapped paths. |
| [Combined gauge windows](studies/wingdam/survey_update/sequence.py) | Verify the same projected mesh and elevations for each window. Reuse fields only for identical discharge on the same bed. One ordered series advances the same parcels for 105 simulated days. Its archived window index and year retain the original dates. No gap filling. |
| [Spatial comparison](studies/wingdam/survey_update/crossed.py) | The key for common particles is the release seed plus ID within one starting bed and first window. When either changes, compare normalized counts in fixed projected squares. [Section profiles](studies/wingdam/survey_update/section_view.py) use exact intersections of mesh triangles with transverse lines, along with separately identified historical spans. |
| [Viewer](studies/wingdam/survey_update/viewer.py) | Accepts completed runs plus registered map features. A self-contained static page embeds all daily counts, focus positions and a sample of recorded motion segments. GIS and scientific analyses use the unrounded numerical archives. |

Rebuilding the shallow-water solutions needs the optional ANUGA environment. Particle replays read validated CSV and NumPy archives and work offline without ANUGA. Additional local survey sources can remain as evidence layers until a measured link to a model parameter exists.

## Flood and mesh extension

Version 0.2 adds an event-driven path alongside the original steady pipeline. The core contains no location constants. The [study adapter](studies/wingdam/hydro2d/README.md) builds a mesh, applies boundary conditions and archives the solver data. Another solver may export the same geometry and fields.

| Boundary | Contract |
|---|---|
| `goldflow cycles --config FILE` | `CycleConfig` links a real base project, continuous daily station series, ordered measured or estimated channel, evidence-labelled host profile, optional pockets and explicitly selected water fields. Missing dates, wrong geometry and missing discharges fail. |
| `hydrology.unstructured` | `bottom_stress` uses SI depth and momentum. `aggregate_cells` reduces cell fields after evaluating local stress. `import_fields` verifies reach coordinates, coverage and discharge before returning a dictionary of `HydraulicField` objects. |
| `particles.storage.simulate_storage` | Accepts fields, interval durations, particle configuration, `BedParameters`, optional per-interval rates and site-renewal indices. One continuous parcel population carries fixed-datum cover and optional `RockPocket` geometry. `StorageResult` contains cumulative event arrays, state, offset and distance indexed by interval then ID. |
| `hydrology.streamlines.Triangles` | Input is a counter-clockwise metre mesh, upstream and downstream cut masks, wetted cells, h, hu, hv and Q. A sparse weighted projection gives balanced crossing directions. |
| `mesh_cycles.read_cells`, `mesh_cycles.trajectories` | `goldflow cycles --cells FILE` reads a solver-neutral [water archive](studies/wingdam/hydro2d/README.md#water-archive-contract), checks the CRS, time window, geometry, reach assignment and reach file digest, then reuses each prepared water solution across dates and seeds. `--linear-stress` selects a continuous interpolation of shear. |
| `particles.mesh.track` | Takes prepared cell states, a projected origin, cell-to-reach texture mapping and the shared forcing and bed parameters. A navigator supplies face distances and neighbours to the same event integrator as the reach path. `PlanarRun` adds cell IDs, E,N positions and sampled travel segments. |
| `particles.slots.SlotSurvey.read` | `--slots FILE` accepts [surveyed polygons](docs/BED_STORAGE.md#using-a-survey-in-two-dimensions) for direct paths. The actual landing position selects a patch. Reach-only pockets are incompatible with this mode. |
| `cycles.replay`, `Replay.daily`, `Replay.write` | Enforce event and mass ledgers. Export hydrograph, inventory, reach and trajectory tables. Scenario drivers in the study directory apply the same snapshot definition across alternatives. |

For a new site, start with the [configuration and data contracts](studies/wingdam/CYCLES.md#another-site). Keep geophysical and drill interpretations as independent layers until their uncertainty and link to the active bed can be justified. The existing `demo` and `run` modes remain the baseline for the rest of this document.

## Steady pipeline

Python 3.11+, src layout. Use type hints at public boundaries, snake_case names with SI suffixes, Ruff formatting and pytest. Shared dataclasses live in `core/models.py`, strict YAML models in `core/config.py`. No application state in solvers. Arrays share positional indices. WGS84 input is longitude first. All spatial joins, stationing and physics use metres in one projected workspace or a labelled synthetic Cartesian frame. Depth is positive down, elevation positive up. Convert grain mm at the engine boundary. Time is in seconds.

1. Data resolves AOI, configurable provider and cache to raster path and metadata. Terrain produces a north-up square grid, DEM derivatives and directed network. Each edge is a straight reach with downstream index (-1 at outlet), hydraulic geometry, fraction of outlet discharge and trap score. Source reaches have no parent.
2. Optional geology and geophysics import observations in the terrain frame. They provide overlays and independent interpretation inputs only.
3. Hydrology maps network and outlet discharge to a steady field per reach. Particles consume this field and a seeded generator to return sampled XY positions and states, final parcel arrays and event counts by reach.
4. Analysis summarizes scenarios, size classes, ensembles and final mass by reach. Visualization consumes results and context. Pipeline handles exports and orchestration. CLI and Streamlit use the same computational path.

## Public interfaces

| Boundary | Entry point | Output |
|---|---|---|
| Configuration | `core.config.load_config(path)` | Validated `Config`. Unknown keys and mixed real/synthetic inputs are rejected. |
| Acquisition | `data.acquire(area, elevation, cache)` | Local path, projected `StudyArea` or full extent, and `DatasetMetadata` |
| Terrain | `terrain.synthetic()` or `terrain.reconstruct(path, area, resolution_m)` | `TerrainModel`, `DrainageNetwork`. Use `load_dem` and `read_network` to bypass inferred routing. |
| Geology | `geology.build(grid, network, data, synthetic)` | `GeologicalModel` with `Borehole` logs and `GeologicalInterval` records, optional bedrock and formation vectors |
| Geophysics | `geophysics.build(grid, network, layer, synthetic)` | `GeophysicalSurvey` or None |
| Hydraulics | `hydrology.solve(network, discharge_m3_s)` | `HydraulicField`, one row per reach |
| Transport | `particles.simulate(network, field, particles, simulation, seed)` | `SimulationResult` with sampled trajectories, final `Particle` arrays and event counts |
| Analysis | `analysis.accumulate(network, result, crs)`, `sizes`, `summarize`, `ensemble` | `AccumulationMap`, tables and statistics |
| Integration | `pipeline.run(config, cache, solver)` | `Experiment` including context, runs keyed by scenario and summaries |
| Presentation | `visualization.render(experiment)`, `geology.cross_section(grid, network, model, survey)` | Standalone HTML and Plotly figure |
| Persistence | `export.export(experiment, directory)` | Actual output directory |

The CLI coordinates computation and export. Streamlit holds one experiment per session and recomputes on form submission. Synthetic generation never runs in the real branch. Enabled optional data with no file warns and skips in real mode. Explicit missing files fail. Replacing a solver requires the `FlowSolver` contract. To test transient forcing directly, supply a time-indexed field callable to `simulate`. Full multidimensional particle trajectories would require a new engine.

## File layout per run

| Path | Contents |
|---|---|
| `catalogue.json`, `config.json` | Provenance, licence text, grid frame, state codes, software versions and resolved inputs |
| `terrain.tif`, `derivatives.npz` | Elevation and aligned x, y, slope, aspect, curvature, flow_direction, flow_accumulation arrays. Synthetic rasters carry the LOCAL tag without assigning a geographic CRS. |
| `network.csv`, `profile_*.csv` | Directed reaches and sampled downstream profiles from each source |
| `intervals.csv`, `formations.json`, `bedrock.tif`, `survey.csv` | Available optional context in the terrain frame. The JSON wrapper records projected coordinates. |
| `summary.csv`, `sorting.csv` | One row per scenario or per scenario and diameter |
| `ensemble.csv`, `quantiles.csv` | Optional draw parameters, seeds, statistics and quantiles |
| `scenarios/<name>/hydraulics.csv` | Geometry, flow and downstream unit vector |
| `scenarios/<name>/trajectories.npz` | `times_s[F]`, `xy[F,N,2]`, `states[F,N]`. The last sample is the end time. Frame zero is pre-release. |
| `scenarios/<name>/particles.csv` | Final attributes, event counts, travel, source, position and state by zero-based ID |
| `scenarios/<name>/accumulation.csv` | Reach centroid, resting mass, relative fraction, kg per metre and event counts |
| `scenarios/<name>/diagnostics.json` | Mass budget. Engine `deposited_mass_kg` includes trapped mass, equal to summary `resting_kg`. |
| `viewer.html`, `section.html` | Optional interactive views with embedded data |

Use `np.load(path, allow_pickle=False)` for NPZ. The simulation stores arrays by particle index, avoiding per-grain Python objects. Sampled trajectories require about 17 × frames × parcels bytes per scenario before compression. Scenario and ensemble draws are independent jobs with explicit seeds. They can be scheduled separately in the future. For larger studies, stream trajectories and partition output before scaling execution. No scheduler or GPU is required.
