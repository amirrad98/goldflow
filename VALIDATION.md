# GoldFlow verification record

## Portable results website

The results-website update passed **135 tests**. Eight new checks cover extraction of all five viewer payload formats, lossless bundle round trips, companion selection, incomplete inputs, path boundaries and compilation from canonical templates. The six current report payloads were also compared against the original HTML exports and matched exactly after gzip decompression and JSON parsing.

The [offline browser check](tests/browser/check_results_site.py) loaded all six current reports in Chrome without HTTP requests. It exercised survey tabs and day selection, flood tabs, recorded journeys, both Plotly companions, original HTML import, an incomplete bundle and a 390-pixel-wide layout. The survey navigation now tolerates unavailable browser history inside a sandbox. These checks verify presentation and transport of existing results; no scientific computation or field-validation claim was added. The standard-library website build does not read the output or raw-data directories.

**Scope.** These tests check the equations as implemented, units, numerical behavior and software integration. The engineering tests establish implementation accuracy. No field tracer recoveries or grade measurements were used to validate particle outcomes. The synthetic channels, contacts and survey cannot establish predictive skill.

## GoldFlow 0.3 field evidence and transport tests

The [survey guide](studies/wingdam/survey_update/README.md) gives the study design and commands. **127 tests passed** on Python 3.12. The [new integration checks](tests/integration/test_survey_sequence.py) test three complete forcing windows, terrain and contact separation, two independent scour renewals, normalized overlap, conditional retention when unequal numbers stop in each half, registration of historical widths and handling of dry gaps. Use the [tested constraints](docs/tested-constraints.txt) for comparable builds.

### What was checked

* **Input identity.** Verified all 21 files in the study’s prepared-data manifest, all 337 gauge days and the dates and flags selected by the three historical windows. Ground grids share a 1 m transform in EPSG 3157. [TRIM](studies/wingdam/survey_update/banks/README.md) returned 157 features in the local request. The offline span test, cached response and fresh query agreed. Source inspections distinguished historical map registrations, an upstream habitat card, 12 optical spans, 24 model cuts, 44 structural orientations at 41 unique locations and 21 collars in the 2020–21 drilling records.
* **Numerical reproducibility.** A clean 47-package runtime installed from the wheel without ANUGA. The ordered 5,000-parcel single release matched the archived first seed exactly in all 21 trajectory arrays, 15 resident fields and eight tabular products. The repeated-1939 CLI also reproduced the reference. The three previous routing treatments retain their historical zone benchmarks. Input digests check each run against its paired field table, mesh and source profile.
* **Water balance.** The [primary archive](outputs/wingdam_surveys/tables/verified_flows.csv) includes 138 flow entries across five series, including reused solutions. The [two extra series](outputs/wingdam_surveys/crossed/verified_flows.csv) add 53 entries. A separate [release test](outputs/wingdam_surveys/june1987/verified.csv) uses the June 1987 spot readings. For each main discharge the last three 120 s intervals must each have outlet mismatch under 0.5% and summed absolute volume change under 1% of interval inflow. Changes in water volume, source and boundary flux are also checked independently. These thresholds assess near-steady numerical closure.
* **Time step.** At 49.3 m³/s [halving the Courant number](outputs/wingdam_surveys/flow/courant/zones.csv) left connected area unchanged in both target zones. Changes in mean depth and stress were under 0.00037% and 0.00057% respectively. [Wider boundaries](studies/wingdam/survey_update/boundary/README.md) also changed local mean stress by less than 0.0011%. Other parts of the creek were more sensitive. The tests do not resolve missing underwater relief or form drag.
* **Two excluded low-flow cases.** [Ten of twelve September combinations](outputs/wingdam_surveys/september/convergence.csv) passed the nominal criteria. Even after 21,600 s, the original centre-sampled 0.379 m³/s case and profile 0.464 m³/s case failed the interior volume-change limit despite good outlet closure. [Smaller time steps](outputs/wingdam_surveys/flow/courant/control.csv) resolved the former. The latter still failed after 10,800 s. Both nominal cases remain excluded. They have no role in particle forcing. Only consistently available flows on both featured surfaces are selectable in the sections.
* **Transport.** The [1,360 single-window runs](outputs/wingdam_surveys/tables/verified_replays.csv) include 96 shorter 28-day controls. The [mixed histories](outputs/wingdam_surveys/sequence/verified.csv) and [June release tests](outputs/wingdam_surveys/june1987/verified.csv) each add 96 runs. The [six-bed comparison](outputs/wingdam_surveys/crossed/verified.csv) uses the same 16 calendar references and adds 80 runs. The [gravel-access tests](outputs/wingdam_surveys/access/verified.csv) add 128, keeping the discharge, hydraulic field and conservative flux tables byte-identical to their baseline on each surface. The total counts each physical simulation once. The 1,760 replays produce 8.80 million parcel histories from paired releases. Those histories are neither independent natural observations nor a calibrated mass of gold.
* **Identity and restart.** All histories with the same 1938 start retain identical day-35 cohorts and initial coordinates. Zero in `first_restart_day` denotes continuous residence through the end. A move and return within a day counts as a restart. [Cell boundary checks](studies/wingdam/survey_update/FACE_CHECK.md) expose temporary numerical stops in the constant-stress scheme. The continuous-shear reference avoids counting these as permanent traps. [Thirty-seven archived reference paths](studies/wingdam/survey_update/README.md) cover 12 single-window treatments, six mixed histories, five extra bed tests, eight pore-entry tests and six 107-day release tests, each with 5,000 parcels.
* **Independent probability check.** Conditional on the 2,090 day-35 survivors in Zones 08 and 18, the implemented exponential scour law gives expected final counts of 1,132.6 and 755.6 with conditional standard deviations of 9.4 and 5.6. The simulated results of 1,130 and 760 fall within one such deviation. Under a finer interpretation of the active sediment, [every occupied reach hits the 1939 disturbance cap](outputs/wingdam_surveys/observations/conditional_cover.csv). This limits how much severity can be inferred.
* **Spatial meaning.** The [five-history intersection](outputs/wingdam_surveys/sequence/intersection.csv) matches seed and ID after the same start. The [six-bed comparison](outputs/wingdam_surveys/crossed/shifts.csv) compares shares on a fixed projected grid after different starts. The [1996 bank check](outputs/wingdam_surveys/observations/bank_residence.csv) shows that even a 5 m shift materially changes apparent containment. The map does not resolve individual field positions.

### Numerical results and delivered files

The 191 water records above refer to 162 distinct surface and discharge combinations (83 on the footprint-averaged surface including the earlier control and 79 on the profile surface). Across them, the largest outlet mismatch over the three closing intervals was 0.48033%. The largest absolute interior change divided by interval inflow was 0.99228%. The largest cumulative water-budget residual was 3.00 × 10⁻⁸ m³. The 1,760 transport runs contain 177,600 daily mass accounts. The maximum absolute residual was 2.67 × 10⁻¹⁵ kg or less against a 1 kg representative release. The low-flow, current-meter, boundary and time-step checks are separate hydraulic controls.

* The [GeoPackage](outputs/wingdam_surveys/Survey.gpkg) passed a database integrity check and geometry readback for [22 layers](outputs/wingdam_surveys/layers.csv). It includes 91 ten-metre squares from the six-bed comparison, plus 95 ten-metre and 276 five-metre squares for the [twelve cases with some pore access](outputs/wingdam_surveys/Scales.png). The two closed cases have no persistent survivors to normalize in either target. The raster was reloaded and compared in all 32 bands. The [Earth overlay](outputs/wingdam_surveys/Survey.kmz) was extracted and read back through LIBKML. All 146 geometries agreed within 1 mm after projection. That tolerance measures the file conversion. It says nothing about spatial accuracy on the ground.
* The [offline viewer tests](studies/wingdam/survey_update/check_viewer.py) check the zone counts against source records, including 12,600 selections in the original five model cases and 135,200 counts across every day and grain size for the other five bed treatments and eight restricted-access tests. Half-zone assignments use full precision before display rounding. Tests check the map tables against unrounded records, the five shared-start histories, 20 motion examples, all 19 evidence panels and desktop and narrow layouts. The section data span 24 cuts, 84 paired discharges and two surfaces (4,032 combinations). The [video](outputs/wingdam_surveys/Replay.mp4) was decoded through all 2,655 frames at 20 fps.
* The [archive instructions](studies/wingdam/survey_update/README.md#reproduce) specify a clean installation and three single-release replay commands. The software, the model configuration and the simulated conditions are separate from the provenance of the field data.

The principal field limitations are unmeasured present-day bathymetry, local sediment grading and pore connectivity, active-layer thickness, unknown gold supply, bar sampling bias, absence of matched stage and missing exposed-fracture geometry. [Priority field measurements](studies/wingdam/survey_update/README.md#highest-value-field-observations) address these uncertainties. Independent recovery or tracer data would be required to establish predictive accuracy.

## GoldFlow 0.2 flood replay

The 0.2 suite passed **95 tests** under Python 3.12 with the GIS, test, hydrodynamics and report extras. The earlier counts below record prior milestones. The [dependency versions](docs/tested-constraints.txt) document the machine used for verification. The [study reproduction guide](studies/wingdam/CYCLES.md#reproduce-the-study) gives the exact offline and solver workflows.

| Check | Evidence and limit |
|---|---|
| Installation and replay | A fresh wheel environment with the 47 core packages and no optional ANUGA installation reproduced the synthetic demo summary. Both springs replayed with reach and triangle routing. The 1939 continuous-shear run also replayed. All 19 arrays per reach run or 21 per direct run matched exactly, including every ID and snapshot. All common CSV exports matched byte for byte. |
| Provenance | The [source checker](studies/wingdam/scripts/sources.py) verifies prepared files using the manifest. The [gauge check](studies/wingdam/flood_evidence/check.py) compared all 337 dates, quality flags and flows against archived agency records. The [estimate controls](studies/wingdam/flood_evidence/ESTIMATES.md) use two alternative schedules and repeat the published reference. |
| Coordinate integrity | The channel, mesh, point overlays, elevation and raster outputs use EPSG:3157 in metres. The reach importer checks projected endpoints and discharge coverage. The cell reader verifies a digest of the paired reach table. GIS export rereads every layer and checks geometry, CRS and attributes. |
| Water solver | A separate [wide-channel benchmark](studies/wingdam/hydro2d/BENCHMARK.md) tests Manning equilibrium, refinement, perturbed depth, source injection and downstream stage. The maximum sampled volume discrepancy across eight idealized cases was below 4 × 10⁻¹² m³. Altering the downstream condition changed the flow appreciably. The benchmark supplies no estimate of field accuracy. |
| Particle mechanics | Tests cover landing, aperture exclusion, mantle closing and reopening, slot torque, dry-out, rewetting, stochastic burial, removal of cover, renewed movement, reversed faces, threshold contours and the absorbing outlet. Mapped openings work only where a grain actually lands. The real study uses no mapped rock pockets. |
| Local shear | Across the main mesh, independent shared-face evaluations agreed within 1.1 × 10⁻¹¹ Pa. The [shelter diagnostic](studies/wingdam/hydro2d/SHELTER.md) checks the projected linear field by a separate sparse weighting calculation, verifies the area integral, and recovers all 11,141 local peaks in the continuously wet subset. It cannot establish the shear inside an actual fracture. |
| Bedrock analogue | The [gravel-on-rock laboratory test](studies/wingdam/bed_evidence/ROCK_ANALOGUE.md) checks the angle and lift formulation using 1,140 observations. Comparison with 554 held-out companion-model results tests the implementation of a force balance. It provides no calibration for local gold capture. |

### Independent checks on the study products

ANUGA completed **141 distinct steady-flow solves**. The four 1939 configurations contributed 29 discharges each. The 1938 control used 27 flows, including two already solved on the main mesh. All 143 archived rows met both convergence checks for the final three 120 s intervals. Across those intervals the maximum outlet mismatch was 0.4992% and the maximum normalized depth change was 0.9896%. The largest sampled absolute water budget residual was 5.84 × 10⁻⁸ m³. These are internal consistency metrics. They cannot measure the difference between simulated and observed water depth.

Run these from the repository root after installing the project. They read the delivered data and do not require a new water solve.

```bash
python studies/wingdam/scripts/validate_cycles.py
python studies/wingdam/scripts/check_paths.py
python studies/wingdam/scripts/check_comparisons.py
python studies/wingdam/scripts/gauge_controls.py --check
```

The checks start with particle states, cumulative counts and coordinates. They distinguish a pickup followed by immediate redeposition from uninterrupted residence. They exclude never-moved source placements and test cover retention in dry or disconnected intervals. The primary model ended day 105 with 1,288 parcels resting and 3,712 exited. The direct model ended with 1,837 resting and 3,163 exited. With the nominal 1 kg release, the largest absolute daily mass discrepancies for seed 42026 were 1.33 × 10⁻¹⁵ and 6.66 × 10⁻¹⁶ kg respectively.

The [2D comparison checks](studies/wingdam/scripts/check_comparisons.py) verify the signed water budgets, exact flow coverage, and independently reconstructed stresses from archived depth and momentum. They test the summaries against per-seed inventories. For spatial comparisons they recount the 27,840 centreline counts and 1,056 sampled raster counts with direct pairwise distances. The moving-circle maps compare eight 2D choices under one bed and release design. They cannot quantify uncertainty in that design.

The final audit compared **720 full trials** (45 designs × 16 seeds), including the 22 hydraulic and routing choices used for ranks. The largest absolute mass discrepancy in those trials was 2.66 × 10⁻¹⁵ kg. All 128 shortened first-crest runs reproduced the corresponding day-3 passage and surface counts. Separate comparisons include 32 earlier-spring controls, 96 changed site-profile runs, 96 settling experiments and 96 tests of the gauge series (32 published and 64 alternative). The trials reuse inputs and are not independent field observations.

Headless Chrome opened both offline study views at 1,390 and 390 pixel widths. Checks covered all 45 scenario selections, the 20 geographical references, both starting cohorts, changes in the search radius, conditional shelter controls, all six grain filters, playback and the 20 individual journey endpoints. We compared the displayed inventories with the numerical exports and inspected all nine rendered report pages.

### Limits on interpretation

* **Hydraulics.** There are no concurrent measurements of channel bed, stage, velocity, or local stress to calibrate the 1939 discharges on the modern terrain. [Atlas coverage](studies/wingdam/hydro2d/WET_WIDTHS.md) supports just 182 of 560 interior comparisons, none in Zones 08 or 18. The inventory uses daily means and quasi-steady water solutions. Check sidewall contact and backwater before drawing local conclusions.
* **Spatial convergence.** Changing the mesh and the stress reconstruction changes routes. The [Zone 05 check](studies/wingdam/hydro2d/FACES.md) identifies stops that coincide with numerical boundaries. A small global mass discrepancy does not establish convergence of the map.
* **Scour and capture.** The exchange model approximates a reversible envelope, without a sediment budget. Turning off renewal removed further losses under identical repeat flows. The dates of the two repeats are hypothetical. Confirm slot geometry and exposure, grain shape, pore clogging, source location and scour histories before interpreting persistent concentrations.
* **Field validation.** Use independent submerged sections and hydrographs to test water levels and velocities. Measure the mobilized layer and resurvey marked substrate patches around flood events. Reserve independent tracer releases and downstream recoveries by size class to test deposition, survival and exit before fitting exploration models.

## Executed checks

With the test and GIS extras installed, `pytest -q tests/scientific tests/unit` passed all 26 cases, including the LAS and LAZ checks. The verification environment used Python 3.12.11, NumPy 2.5.5, SciPy 1.18.1, Rasterio 1.5.2, PyProj 3.8.0 and pytest 9.2.0. Run `pytest -q` to include pipeline integration checks. Optional LiDAR tests skip when their readers are absent.

| Check | Acceptance criterion |
|---|---|
| Rectangular flume | For 4 m width, 2 m depth, 0.01 slope and Manning n = 0.04 s/m^(1/3), Q = 20 m³/s gives radius 1 m, velocity 2.5 m/s and stress 98.1 Pa. Additional flumes recover prescribed stresses at 1 m depth. |
| Dry boundary | All 1,000 immediately released grains stay at the source with zero motion time and one deposit each. The mass matches an independent sum of spherical grain masses to relative tolerance 10⁻¹². |
| Selective entrainment | At 1.5 Pa, 1 mm quartz and 0.1 mm gold move while 1 mm gold remains at rest. The fall-speed equation approaches Stokes settling at small diameter. |
| Stochastic deposition | In an 80 s constant-stress test without restart or traps, the moving fraction of 5,000 bedload grains lies within five binomial standard errors of exp(−λt), for both 0.5 s and 80 s steps. This checks sampling of the specified rate law. |
| Flow pulse | Dry, wet and dry intervals cause deposition, restart and renewed deposition. With restart disabled, trapped parcels remain immobile. |
| Confluence and outlet | Synthetic parent discharges sum to the downstream flow. In a single long step, fine grains from both sources traverse the correct lengths, end at the outlet and carry exactly the assigned mass within floating-point tolerance. An empty accumulation map has finite zeros. |
| Accounting | Repeated deposition counts minus remobilization counts equal the final resting count. Per-reach mass excludes grains that moved again. Changing only the frame count preserves final states and positions. |
| Terrain and data | A tilted plane yields the known slope, aspect, curvature, D8 direction and upstream cell counts. A flat plane fails explicitly. Tests reject angular and foot-based computational grids, exercise AOI masks, provider caching and licence fields. The cache test substitutes a tiny local window for network access. |
| Subsurface | Angled logs yield the expected contact. A hole stopping in gravel supplies no contact. The midpoint interpolation matches the mean of two equally distant contacts. Missing optional layers are handled separately from malformed survey values and overlapping intervals. |

## Reproduced synthetic run

Two calls to `run(load_config("configs/synthetic_demo.yaml"))` produced identical saved XY and state arrays across all four scenarios. Each used seed 42, 2,000 equal-weight parcels, 900 s duration and 1 s timestep. All positions were finite. In each run every parcel was released, its motion time was bounded by the run duration, and its deposits minus restarts equalled one if resting and zero otherwise.

| Q (m³/s) | Mean distance (m) | In motion (kg) | Deposited (kg) | Trapped (kg) | Exited (kg) |
|---:|---:|---:|---:|---:|---:|
| 0.5 | 51.59 | 0.039 | 0.823 | 1.138 | 0.000 |
| 3 | 173.18 | 0.179 | 0.481 | 1.116 | 0.224 |
| 10 | 274.36 | 0.062 | 0.365 | 0.895 | 0.678 |
| 30 | 338.73 | 0.038 | 0.151 | 0.928 | 0.883 |

The source mass is an arbitrary 2 kg in each run. The largest absolute engine budget residual was 4.45 × 10⁻¹⁶ kg or less. The four table categories plus unreleased mass partition that source. Resting mass includes both deposited and trapped material. The `retention_fraction` metric counts all mass that has not exited, including any unreleased parcels. For partial-release experiments, also report released mass explicitly.

As a timestep check, changing only the parcel count to 5,000 and running the normal scenario with 0.5, 1 and 2 s steps yielded mean travel distances of 170.62, 170.03 and 170.73 m respectively. Random draws change with step count. This is a one-seed sensitivity check, insufficient to establish numerical convergence. Repeat across independent seeds and hydrograph resolutions before using differences between close scenarios.

## Scientific risks and next tests

1. The dominant downhill raster path can end at a masked boundary, miss tributaries or stop at flats. Check the actual outlet and profile against surveyed hydrography. Confirm horizontal and vertical datums, elevation units, acquisition date, licence and survey coverage. A surface model can include vegetation and bridges.
2. Rectangular normal flow omits backwater, lateral currents and overbank flooding. Independently measure discharge, stage, width, roughness and velocity before calibrating local shear. Verify water balance for custom networks.
3. Total boundary shear is a proxy for grain stress. Dense flakes, hiding, armouring and trap persistence may depart substantially from the illustrative laws in [transport methods](docs/TRANSPORT.md). Use size-resolved settling and entrainment experiments, then compare recovery fractions and distances against withheld tracer observations.
4. Borehole interpolation can extrapolate far beyond contacts and violate lower bounds from unfinished holes. Flag unsupported areas and evaluate against withheld logs before interpreting geometry. Geophysical anomalies are nonunique. The optional layers do not modify transport.
5. The ensemble explores selected parameter ranges. It omits structural model error and spatial correlations. Quantiles from a small ensemble are descriptive. Grade estimation would require independent source-flux, sediment-volume and assay data, plus out-of-sample validation.

## End-to-end checks

The original framework suite passed **36 tests** with the GIS extras installed. Ten integration cases cover the four-scenario CLI, trajectory and CSV agreement, a georeferenced artificial valley raster, re-import of reach geometry, water-balance rejection, optional data disabled, deterministic uncertainty draws, separate rerun directories, malformed configurations and missing DEMs. Those original tests used no real-area observations. The public adapter was exercised with offline windows and a cache substitute. Live availability, licences at the time of use and local coverage must be checked for each study.

Headless Chrome loaded the exported HTML without an external server. Playback advanced, paused and reset. Scenario and accumulation controls, formation, borehole and survey overlays, and the linked Plotly section were exercised. The Streamlit workbench loaded the same controls and a form submission changed the result from 2,000 to 1,000 parcels. These were browser smoke checks separate from pytest.

The built wheel was installed separately in a fresh Python 3.12 environment without GIS extras. Its CLI produced a byte-identical demo summary to the editable installation. Ruff lint and formatting checks passed. The development environment passed `python -m pip check`. The [tested dependency snapshot](docs/tested-constraints.txt) records installed third-party versions for optional use as pip constraints with Python 3.12.


## Follow-on real-data regression

The [Lightning Creek study](studies/wingdam/README.md) added five offline integration tests. The full suite passed **41 tests** with the GIS extras installed. It checks the prepared input hashes, CRS and valid LiDAR support along the route, observed flow quantiles, interpreted drill holes, separate magnetic reference levels and median-flow mass accounting. A second execution of all four scenarios reproduced the trajectories exactly. Rebuilding the study from archived inputs reproduced all 21 prepared file hashes. The 320 one-hour sensitivity runs were also repeated with matching numerical tables.

A separate continuation confirmed that all four baseline cases reproduced the exact positions and states at one hour. The 4,290 mobile-then-resting parcels counted across eight seeds and four scenarios all exited by hour four. This is a model behaviour check under fixed flows and no additional trapping. Whether real material is retained at these sites remains untested.
