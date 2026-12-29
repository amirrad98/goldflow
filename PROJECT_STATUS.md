# GoldFlow 0.3.0 status

The [survey update](studies/wingdam/survey_update/README.md) adds footprint-averaged LiDAR, gravel mixtures sampled at landings, dated water viscosity, three gauge windows in calendar order, a [comparison of six beds](outputs/wingdam_surveys/Beds.png), 24 [historical bank spans](studies/wingdam/survey_update/banks/README.md) and an [interactive zone viewer](outputs/wingdam_surveys/Survey.html#sequence). The archived 0.2 calculations remain available for comparison. The largest unresolved constraints are the present submerged bed, gravel packing, gold supply and independent observations of transport.

The [multi-flood study](studies/wingdam/CYCLES.md) supersedes the one-hour control for questions about persistence. Both the reference and direct path solver use surveyed inputs and a hypothetical release. The [validation record](VALIDATION.md) separates numerical checks from field calibration. The study does not locate modern bedrock fractures or estimate ore grade.

**Functional proof of concept delivered.** The synthetic experiment runs on a CPU from a Python installation. The [follow-on Lightning Creek case](studies/wingdam/README.md) exercises the real-data branch on 2024 LiDAR, historical gauge flows and independent subsurface observations. All location-specific preparation, observations and assumptions are confined to the study directory. The physics has no site-specific rules.

| Workstream | Delivered | Main remaining limitation |
|---|---|---|
| 1 · Architecture | SI contracts, typed configuration, pipeline, CLI, reproducible exports | In-memory scenarios |
| 2 · Acquisition | Local files, AOI forms, provider registry, cached Copernicus window, provenance | Public window and caching tested offline. More portals require adapters. |
| 3 · Terrain | Synthetic tributary network, GIS alignment, derivatives, drainage, profiles, optional LAS/LAZ | Automatic extraction retains one main stem |
| 4 · Geology | Oriented logs, incomplete holes, assays, formation maps, bedrock IDW, cross-section | Unknown interpolation uncertainty |
| 5 · Geophysics | Scalar raster, point and profile import, overlays and inversion protocol | One survey product per run, no inversion |
| 6 · Hydraulics | Manning reaches and ANUGA wet/dry 2D snapshots, water budgets, mesh alternatives | Steady response within a day and unmeasured submerged topography |
| 7 · Particles | Six states, gravel burial and scour, surveyed slot polygons, re-exposure and direct 2D tracking with cell or interpolated stress | No mapped modern slots at the study site or calibrated pore properties |
| 8 · Analysis | Reach and zone inventories, continuous residence, grain sorting, matched releases, common spatial windows on eight 2D cases, sensitivity to gauge estimates and sediment sampling | No inverse fit or grade calibration |
| 9 · Viewer | Offline daily maps, individual 2D paths, scenario comparison, Plotly section, Streamlit reruns | Geographic inputs supplied through YAML, sampled playback |
| 10 · Verification | Unit, integration and scientific tests, flume benchmark, archive audits and offline browser checks | No independent field validation |

## Handover

The [quick start](README.md) and [architecture](ARCHITECTURE.md) explain the commands and file layout. The demonstration is reproducible from `configs/synthetic_demo.yaml`. The supplied `outputs/synthetic_demo` folder contains the four complete scenarios. The separate `outputs/synthetic_ensemble` folder holds the normal-flow sensitivity run. Generated result folders are excluded from version control. The source tree includes synthetic fixtures and code to regenerate them.

For the next study, establish a valid footprint, projected CRS and vertical datum. Verify the channel route and hydraulic measurements. Record provenance and licences, then calibrate and test against withheld observations following [VALIDATION.md](VALIDATION.md).
