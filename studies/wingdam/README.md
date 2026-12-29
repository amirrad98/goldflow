# Lightning Creek at Wingdam, British Columbia

**For multi-flood storage, start with the [new study](CYCLES.md), [persistence map](../../outputs/wingdam_cycles/Persistence.html) and [2D parcel journeys](../../outputs/wingdam_cycles/Paths.html).** This page documents the original fixed-bed control and the shared acquisition and processing steps. The original passage times below do not include flood burial, exposure or the new 2D flow solver.

**A transport experiment on a real 2.88 km reach.** The extent follows the main stem around the historical Water Survey of Canada gauge. It includes 193 model reaches in a 1,590 m × 2,400 m terrain window. The data snapshot was acquired on 28 December 2026 UTC. The surface is from June 2024. Historical discharge scenarios come from three partial seasons in 1938–40.

[Open the offline study](../../outputs/wingdam_lightning/Lightning_Creek.html) · [Two-page printable summary](../../outputs/wingdam_lightning/Lightning_Creek.pdf) · [Particle player](../../outputs/wingdam_lightning/viewer.html) · [Projected section](../../outputs/wingdam_lightning/section.html) · [GIS layers](../../outputs/wingdam_lightning/Lightning_Creek.gpkg) · [Run settings](wingdam.yaml) · [Sources and checksums](sources.json)

## Finding

At the median of the recorded days, **1.56%** of the release was at rest after travelling for some distance. Another **20% never moved**. All of that immobile fraction was 3 mm material at the inlet. The remaining 63.80% was moving and 14.64% had passed the downstream boundary.

**The visible patches were temporary.** Continuing exactly the same median-flow experiment put all 78 parcels that had travelled and stopped at one hour past the outlet by minute 85. Across four flows and eight seeds, all 4,290 parcels in this category crossed the outlet within four hours. The baseline uses a fixed bed, positive restart rates for mobile sizes and no added burial traps. These assumptions strongly favour eventual passage. A real bed may shelter, bury or later expose grains.

We used an arbitrary gold supply. There is no calibration against recovered grains, hydraulic surveys, bed samples or grades. The map cannot identify natural concentrations, establish resource potential or reconstruct a buried channel.

![Study view with the observed terrain, one-hour scenario comparison and four-hour continuation](preview.png)

## One-hour experiments

Each percentage is a fraction of the same hypothetical 1 kg release in its own run. All particles have been released by minute five. Four mutually exclusive categories sum to 100%. The final column continues the run under identical forcing.

| Historical statistic | Flow (m³/s) | Never moved | Rested after travel | Moving | Exited | Mean path (m) | Exited by 4 h |
|---|---:|---:|---:|---:|---:|---:|---:|
| P10 | 0.51 | 40.00% | 3.00% | 57.00% | 0.00% | 741 | 60% |
| P50 | 3.37 | 20.00% | 1.56% | 63.80% | 14.64% | 2,030 | 80% |
| P90 | 13.68 | 0.00% | 6.54% | 13.18% | 80.28% | 2,819 | 100% |
| Highest recorded daily mean | 49.30 | 0.00% | 0.00% | 0.00% | 100.00% | 2,881 | 100% |

The numerical results include [mass balance](../../outputs/wingdam_lightning/transport_budget.csv), [size classes](../../outputs/wingdam_lightning/by_diameter.csv) and [four-hour trajectories summarized every 150 s](../../outputs/wingdam_lightning/retention_through_time.csv).

- **Rested after travel** means a final state of deposited or trapped with strictly positive path length. **Never moved** means a stopped parcel with zero travel. The generic viewer and `summary.csv` include both categories in `resting_kg`. Its retention fraction additionally counts grains still travelling. The study map uses only the first category. `by_reach.csv` separates them.
- **Exited** means a parcel crossed the outlet. Its mass remains accounted for. Distances include zero paths and end at the downstream boundary. Stops and restarts are events, so they can outnumber the released parcels.
- The map encodes nominal mass by reach with a shared square-root colour scale. Its nominal grams per reach scale linearly with the chosen source mass. They give no measured concentration or assay value. Reach lengths are roughly 15 m. The animation displays 250 sampled parcels, 50 per class. The full viewer samples 500 and the trajectory archives include all 5,000. Symbols overlap on a one-dimensional route.
- At P50, mean distances for 0.05, 0.1, 0.5, 1 and 3 mm particles were 2,867, 2,778, 2,293, 2,215 and 0 m. At P90 the four smaller classes all exited. Only 3 mm grains remained at one hour. This is why a higher flow can yield a larger resting share at a fixed time.

### Sensitivity and observation time

We repeated ten settings at each flow for seeds 42026–42033, giving 320 one-hour runs. Each setting changes one input from the baseline. Random streams diverge after paths and event times change. The following values are means across eight seeds. The selected seed shown above need not equal the means below.

| Setting | P50 rested after travel | P50 exited | P90 rested after travel |
|---|---:|---:|---:|
| Base | 1.46% | 14.50% | 6.32% |
| Manning n = 0.035 | 2.58% | 40.00% | 17.35% |
| Manning n = 0.055 | 0.70% | 0.00% | 2.53% |
| Width proxy at +0.20 m | 1.43% | 30.14% | 3.57% |
| Width proxy at +0.75 m | 1.13% | 0.00% | 19.38% |
| Elevation smoothing σ = 60 m | 1.30% | 18.01% | 3.08% |
| Uniform trap score 0.05 | 14.18% | 14.00% | 16.96% |
| Release among the first 20 reaches | 5.68% | 32.17% | 5.25% |
| Exclude estimated days from flow statistics | 1.55% | 29.88% | 7.22% |
| Time step of 1 s | 1.50% | 14.47% | 6.32% |

The P50 band with the greatest mean resting mass after travel shifted from 2,400–2,500 m at n = 0.035 to 1,900–2,000 m at n = 0.055. The base case peaked at 2,200–2,300 m. Distributing the release among the first 20 reach starts shifted the peak to 200–300 m. Bands assign each reach to the bin containing its midpoint, so the precision of the endpoints is limited by the reach length. The final band spans only 81 m. No inference about a preferred natural trapping site follows from this exercise.

The artificial trap score changes both burial probability per stop and exchange rates. It is a stress test without evidence for that particular value. No probability distributions for these settings are known. These ranges are sensitivity results and have no confidence-interval interpretation.

[320 runs](../../outputs/wingdam_lightning/sensitivity.csv) · [Means, minima, maxima and sample deviations](../../outputs/wingdam_lightning/sensitivity_summary.csv) · [Raw post-motion counts by reach](../../outputs/wingdam_lightning/sensitivity_reaches.csv) · [Mean nominal mass in distance bands](../../outputs/wingdam_lightning/sensitivity_bands.csv)

## The gauge record and daily replay

[Water Survey of Canada station 08KE004](https://wateroffice.ec.gc.ca/station_metadata/reference_index_e.html?stnNum=08KE004) is discontinued. The [ECCC daily archive](https://api.weather.gc.ca/collections/hydrometric-daily-mean/items?STATION_NUMBER=08KE004&limit=1000&f=json) returned 337 distinct days, with 35 agency-estimated values. Its gross contributing area is about 205.2 km². The reported gauge location falls 79.2 m from the model centreline near kilometre 0.987, and 76.7 m from the mapped atlas line. We left the station at its recorded coordinates. We applied its flows over this short reach and ignored lateral inflows, including any contribution from Everton Creek.

Daily means were rounded to 0.001 m³/s to remove floating-point noise, retaining dates and flags. We pooled the available days and used ordinary linearly interpolated sample quantiles. P90 is the 90th percentile of recorded daily means. About 10% of these days exceed it. The highest reported day was 16 May 1939 at 49.3 m³/s. Omitting flagged days gives 0.51, 3.68, 13.08 and 49.30 m³/s. The data cannot represent winter conditions, a full-year distribution, a return period, an instantaneous flood peak or current flow.

The second experiment applies each daily mean as a piecewise-constant hydraulic field for one day. Every contiguous window starts empty, with one nominal kilogram and a uniform random release time across that window. There are 100 parcels per day on average, with exactly equal class counts over each window. Each day carries its ending state into the following day within the same window. The engine resolves travel, stop, restart and exit times between daily updates. No interpolation bridges missing periods.

| Window | Days | Estimated | Parcels | Never moved | Rested after travel | Moving | Exited |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 May–31 Oct 1938 | 184 | 18 | 18,400 | 3,468 | 28 | 8 | 14,896 |
| 1 Apr–31 May 1939 | 61 | 16 | 6,100 | 0 | 0 | 5 | 6,095 |
| 1 Jun–31 Aug 1940 | 92 | 1 | 9,200 | 990 | 850 | 6 | 7,354 |

Numbers in the last four columns are **end-of-window parcel counts**. The windows cover different seasons and use seeds 42026, 42027 and 42028. These are hypothetical replays over the 2024 surface. Neither historic creek morphology nor actual historic gold inputs were reconstructed.

[Daily discharge](derived/daily.csv) · [Scenario inputs](derived/flows.csv) · [End-of-day counts](../../outputs/wingdam_lightning/daily_replay.csv) · [Final classes](../../outputs/wingdam_lightning/daily_replay_sizes.csv) · [12-hour step comparison](../../outputs/wingdam_lightning/daily_replay_timestep.csv)

## From the public data to the model

### Terrain and channel

The [GeoBC LiDAR collection](https://catalogue.data.gov.bc.ca/dataset/d08b2795-d192-4377-8056-eccef50296e6) supplies the June 8, 2024 ground surface, contract OP24BMRS001. See the [project metadata](https://nrs.objectstore.gov.bc.ca/gdwuts/metadata/accuracy_rpts/2024/op24bmrs001_summary.pdf) and source URLs in the manifest. The horizontal CRS is NAD83(CSRS) / UTM zone 10N, EPSG:3157. Elevations reference CGVD2013 in metres. The terrain window spans E 568750–570340 m and N 5876900–5879300 m. The inlet is near 53.056763° N, 121.951241° W, and the outlet near 53.040691° N, 121.973954° W. These are model boundaries.

1. We merged three 1 m ground DEM tiles, 093H001 1_3_2, 1_3_4 and 3_1_2. The source rasters use compound EPSG:6653. Their horizontal and vertical components are preserved in the GeoTIFF CRS and tags. There are 2,494 off-route no-data pixels in 3,816,000 cells. The science grid preserves the holes. The shaded display identifies them with a blue-grey mask. Two more eastern DEM tiles were checked during selection.
2. We read 122,432,674 and 115,831,439 raw LAZ records from the two tiles covering the route. `total_returns.tif` counts class 1 and 2 returns inside the study area. `ground_returns.tif` counts class 2. Class 7 noise and class 12 high-angle returns were excluded. Outside the point tile footprints the count is unknown (65535). Zero inside means no retained returns. Counts include multiple returns per pulse. The model uses the provincial DEM as the ground product.
3. We clipped and projected the [Freshwater Atlas stream network](https://catalogue.data.gov.bc.ca/dataset/92344413-8035-4c08-b996-65a9b3f62fca) and [river polygons](https://catalogue.data.gov.bc.ca/dataset/f7dac054-efbf-402f-ab62-6fc4b32a619e). Lightning Creek has blue line key 356362152. We placed the upstream and downstream seeds near the clipped ends and required a continuous, non-self-intersecting path. The search is limited to a 45 m stream corridor. It favours locally low, flat, open cells near the atlas alignment. This is a heuristic for an approximate watercourse. See [channel.py](scripts/channel.py) for the scoring coefficients, eight-neighbour least-cost path and smoothing.
4. The smoothed 2,895.7 m path is 4.62 m from the atlas line at the median sampled section, with a maximum offset of 41.27 m. Its centre has a median 16 class 1–2 returns/m² compared with 43.05 on the flanks. The route is an estimate and planar offsets can include datum, cartographic and channel-change effects.
5. We sampled 580 perpendicular transects about 5 m apart, extending 45 m either side at 0.5 m spacing by interpolation. Each local elevation reference is the 20th percentile within 5 m of the centre. The width proxy is the connected span around the centre under that reference plus 0.35 m. We used a seven-section running median. The 190 coincident atlas polygons have a 25.47 m median span versus 18.00 m for the local proxy at those sections. Different stages and mapping conventions could explain some of that difference. It is substantial enough to warrant the width sensitivity test.
6. We smoothed the reference profile with a Gaussian of σ = 30 m, using reflected differences at the endpoints. Straight chords between every third section yield 193 reaches with a combined length of 2,881.26 m and fall of 36.84 m. Reach gradients range from 0.00532 to 0.02102 m/m. Estimated widths range from 12 to 29 m. All reaches slope downstream without imposing an artificial minimum slope.

This topographic LiDAR cannot establish the depth of submerged gravel or channel bathymetry. The low terrain reference is a proxy for the longitudinal gradient. Do not interpret the width threshold as a measured water stage.

[Elevation grid](derived/elevation.tif) · [Cross-section measurements](derived/cross_sections.csv) · [Channel geometry](derived/network.csv)

### Geology and boreholes

The [BCGS bedrock map](https://catalogue.data.gov.bc.ca/dataset/ef8476ed-b02d-4f5c-b778-0d44c9126144) intersects the line over approximately 1,415 m of Snowshoe Group greenstone/greenschist (PS_C), 244 m of dioritic intrusions (LPd_C) and 1,222 m of undivided Snowshoe Group metamorphic rocks (HPS_C). These are lengths on mapped polygons beneath potential cover. The [fault layer](https://catalogue.data.gov.bc.ca/dataset/c94e0c13-5385-49c1-9922-822e10135fc6) contains a thrust trace. Ten of 31 geological field stations from [ARIS 42607](https://apps.nrs.gov.bc.ca/pub/aris/Detail/42607) are in the map window at least 473 m off the route. We retained coordinates, available accuracy and coarse observation flags. A false flag means the selected description was absent from the notes.

| Hole | Total along-hole length | Intervals | Evidence and treatment |
|---|---:|---:|---|
| WD14-RC01 | 73.15 m | 34 | The authors reconsidered a possible rock intercept. Treat as unconfirmed. Preserve the 0.91–1.98 m log gap. |
| WD14-RC02 | 103.63 m | 65 | Interpreted contact at 87.5 m from cuttings. |
| WD14-RC03 | 85.34 m | 64 | Interpreted contact at 68 m from cuttings. |
| CVG-10-10 | 53.95 m | 20 | First weathered schist at 49.07 m. Gravel recurs at 49.99–50.90 m above more schist. |
| WUG11-05 | 145.69 m | 23 | Starts underground in rock. Dip −5.48°, bearing 257.0289°. No surface depth-to-rock interpretation. |

- [ARIS 35071](https://apps.nrs.gov.bc.ca/pub/aris/Detail/35071) supplies the 2014 reverse-circulation fence. See PDF page 36, Table 3 and section 5.2, and Table 7 on PDF pages 61–66. The collar UTM zone is taken as WGS84 / 10N following the report header. Depths follow logged endpoints over rounded summary lengths. A contradictory year in the text was resolved using Table 3. A phyllite cutting is insufficient to infer a secure, in-place contact.
- [ARIS 36142](https://apps.nrs.gov.bc.ca/pub/aris/Detail/36142), PDF page 26 Table 8, supplies the 2010 sonic log. The four surface holes are treated as vertical. [ARIS 32764](https://apps.nrs.gov.bc.ca/pub/aris/Detail/32764), PDF page 23 and pages 44–46, supplies the inclined underground log. We used the reported dip in degrees and grid azimuth. Both use NAD83 / UTM 10N as indicated by the reports. The underground log retains gaps at 107.17–107.19 and 110.18–110.80 m. Its collar is 51.79 m below the 2024 terrain level. Its projected trace extends past the map boundary. The four other underground collars in this report lie west of the window.
- The five collar positions are 41–69 m from the centreline. The four surface collar elevations exceed LiDAR by 3.14, 3.70, 4.92 and 10.82 m. Historical vertical datums and topographic changes are unresolved. We use simplified lithology codes and retain interpretations separately. No interval was coded as a confirmed top-of-bedrock constraint. We therefore generated no interpolated bedrock surface. The longitudinal section projects each interval onto the nearest channel position, so the three nearby RC holes overlap there. The study's Subsurface tab displays the five columns separately in along-hole metres.
- The [GWELLS catalogue](https://catalogue.data.gov.bc.ca/dataset/e4731a85-ffca-4112-8caf-cb0a96905778) returned three wells in the wider search, all outside the footprint. No water-well log was used. No historical gold assay was converted into particle supply, hydraulic roughness, a trapping score or predicted grade.

[Hole coordinates and interpretations](derived/collars.csv) · [206 interval records](derived/logs.csv) · [Field stations](derived/field_stations_2023.csv)

### Geophysical measurements

| Source | Usable data | Limits |
|---|---|---|
| [ARIS 32493](https://apps.nrs.gov.bc.ca/pub/aris/Detail/32493) | 172 local GPS positions on a 2011 geophysical line, 0–870 m. Approximate ground magnetic profile, 55,960–56,690 nT. | Digitized from a printed normalized graph. The report discusses possible scrap iron. Do not interpret a peak as gold. |
| [ARIS 39999](https://apps.nrs.gov.bc.ca/pub/aris/Detail/39999) | 5,168 of 659,912 rows from the 2020 triaxial airborne magnetic XYZ file, including 135 within 25 m of the model line. Final TMI approximately 55,263–55,365 nT in the window. | Partial coverage of the lower reach. The 2021 Geosoft database was acquired but not decoded. |
| [ARIS 42501](https://apps.nrs.gov.bc.ca/pub/aris/Detail/42501) | 4,861 of 388,317 drone magnetic rows from 2024 lie in the southern part of the terrain. | All are south of the outlet, at least 100 m from the route. Coverage is shown separately. |
| [ARIS 40787](https://apps.nrs.gov.bc.ca/pub/aris/Detail/40787) | 2021 induced-polarization archives and GPS records. | The 268 parsed waypoint entries lie outside this window. Excluded. |

For 2011, the source normalized the magnetic readings about 56,000 nT. We sampled the plotted curve on PDF page 17 near GPS stations from pages 26–27. The missing station numbers 44–46 remain omitted. We rendered at 216 dpi, located the dark-blue curve around each position, transformed pixel height using the printed axis and rounded to 10 nT. This rounding is display precision only. No raw TMI table or verified error distribution was available. The line is 44–585 m from the creek. Section positions are nearest projections and can repeat.

The 2020 [digital attachment](https://apps.nrs.gov.bc.ca/pub/aris/Report/39999Z.zip/) contains a WGS84 / UTM 10N XYZ file. We checked the easting and northing against its geographic coordinates to within 0.03 m before transforming to the study CRS. We retained `nT_Final` as `value` and separately preserved the residual and IGRF channels. The 2024 [digital attachment](https://apps.nrs.gov.bc.ca/pub/aris/Report/42501Z.zip/) uses a different correction including a 55,151 nT reference. The studies have different acquisition heights, times and processing. We made no common grid or inversion.

We reviewed additional resistivity and IP records ([31599](https://apps.nrs.gov.bc.ca/pub/aris/Detail/31599), [34116](https://apps.nrs.gov.bc.ca/pub/aris/Detail/34116)), airborne EM documentation ([34144](https://apps.nrs.gov.bc.ca/pub/aris/Detail/34144)), [2018 magnetic mapping](https://apps.nrs.gov.bc.ca/pub/aris/Detail/37754) and [2022 drilling/IP](https://apps.nrs.gov.bc.ca/pub/aris/Detail/41939). Printed inversion sections, proposed drill targets and incomplete or off-footprint logs were not treated as georeferenced measurements. The [assessment index](derived/assessment_index.csv) lists the 29 representative report locations found in the wider search box. A report location alone cannot establish survey coverage. This is a targeted public-data snapshot. Private, unavailable and unindexed holdings may exist.

[2011 ground profile](derived/magnetic_profile.csv) · [2020 airborne data](derived/aeromagnetic_2020.csv) · [2024 drone data](derived/uav_south.csv)

## Model assumptions and verification

- **Geometry and flow**. Use an independent rectangular normal-flow calculation in each reach. For depth h, width B, slope S and area A = Bh, hydraulic radius R = A / (B + 2h). Solve Q = A R^(2/3) √S / n and use U = Q / A and τ = ρgRS. Constant n = 0.045 s/m^(1/3) is an illustrative rough creek assumption. [USACE roughness guidance](https://www.hec.usace.army.mil/confluence/rasdocs/ras1dtechref/6.4/performing-a-dam-break-study-with-hec-ras/mannings-roughness-coefficients) motivates sensitivity testing. No site roughness measurement was available. These calculations omit floodplain activation, backwater, bed change and stage-dependent resistance. In particular, fixed widths at the smallest and largest flows are uncertain.
- **Particle release**. For steady scenarios the seed is 42026. The supply is an upstream pulse with independent uniform release times from 0 to 300 s. Each size gets exactly 1,000 computational parcels. Each parcel carries a statistical weight of 0.2 g, independent of the physical mass of one grain. Density is 19,320 kg/m³ and the settling multiplier is 0.8. Both are assumptions. The timestep is 2 s over 3,600 s, with 241 frames and substeps at reach boundaries or exchange events.
- **Mechanics**. [Equations, constants and references](../../docs/TRANSPORT.md) describe Ferguson–Church settling, Soulsby–Whitehouse entrainment, the Rouse screening criterion, capped saltation speed and exponential waiting times. Total boundary shear is used as a proxy for grain shear. The five critical stresses are about 0.642, 0.799, 2.905, 7.472 and 29.442 Pa. At P50, inlet shear is below the 3 mm threshold and the minimum along-route stress exceeds the 1 mm threshold. The median-flow case has 0.21 m median depth, 0.89 m/s median velocity and 26.68 Pa median shear. These are model outputs. See [all hydraulic summaries](../../outputs/wingdam_lightning/transport_budget.csv).
- **Context**. Following the complementary evidence approach of [Eberle et al. (2017)](https://doi.org/10.1016/j.jappgeo.2016.10.023), the geological and geophysical layers share a coordinate frame but retain independent provenance. They do not change velocity, the release location, trapping or grain density. The engine uses the modern main stem and prescribed scenarios only. It cannot distinguish historical workings, palaeochannels, mineral sources or modern recovery potential.
- **Verification**. All 41 repository tests passed with the GIS extras. Independently reconstructed mass fractions sum to one and the largest absolute one-hour engine imbalance is 2.23 × 10⁻¹⁶ kg or less. Reach discharge, path lengths, event balances, frame ordering, absorbing exits and final states were checked. Repeating the four runs reproduced all trajectory arrays. Repeating the 320-run suite reproduced its numerical table. In all four baseline cases the four-hour continuation at one hour matched the saved positions and states exactly. Reducing 2 s to 1 s changed the eight-seed mean fraction resting after travel by at most 0.035 percentage points. Splitting daily forcing into half-day steps changed cumulative exits by at most 0.0164 percentage points of a window's total mass. Reprocessing the archived sources reproduced all 21 prepared-file checksums.
- **Field priorities**. First obtain contemporary cross-sections, bathymetry, stage, discharge and velocities over several flows, tied to a surveyed gauge. Next survey substrate size, bed exposure, storage features and the location, size and timing of real input. Reconcile vertical datums and independently test the rock contacts before interpolation. Fit exchange parameters on one set of observations and compare predictions with withheld sediment-tracer recoveries or repeat samples. Software checks do not measure field accuracy.

## Reproduce the results

The HTML file opens offline in a browser with no Python requirement. Select a discharge, inspect the channel or choose **Particles** and press **Play**. The **Gauge record** tab has a separate timeline. The **Subsurface** tab switches geological and geophysical overlays. **Sensitivity** compares the independent experiments. Keep the directory structure for companion links and open the GeoPackage in QGIS. The 15 layers include the four scenario lines, observations and the channel. Load `derived/elevation.tif` separately as the terrain. The `simulation_*` layers store `rest_after_motion_kg` and `never_moved_kg` separately.

Run these commands from the repository root with Python 3.11 or newer. The prepared study works without network access after installation. We tested Python 3.12.11.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[gis,test]'
goldflow run --config studies/wingdam/wingdam.yaml --output outputs/wingdam_rerun
streamlit run app.py -- --config studies/wingdam/wingdam.yaml
```

The CLI exports the standard particle player, projected section, GeoTIFF and numerical results. If the requested destination already contains files, GoldFlow prints a numbered sibling directory. In the following commands use that actual output path. The supplementary scripts are specific to the supplied study settings and use data from the original `wingdam.yaml`. They reproduce the sensitivity sweep, extended-duration check, seasonal replays, GeoPackage and offline study.

```bash
S=studies/wingdam/scripts
OUT=outputs/wingdam_rerun
python "$S/sources.py" --derived
python "$S/check_runs.py" --output "$OUT" --sensitivity
python "$S/replay.py" --output "$OUT"
python "$S/gis.py" --output "$OUT"
python "$S/brief.py" --output "$OUT"
pytest -q
```

To regenerate the optional two-page summary of these archived results, install `reportlab==5.2.0` and run `python "$S/print_report.py" --output "$OUT"`. It includes fixed text describing this study and should not be reused for changed inputs.

The source cache is optional. We retained the downloaded inputs locally in `studies/wingdam/raw/`. The portable flood study includes the two archived gauge responses. It omits the rest of this cache, including the two large compressed LiDAR tiles. Use the following only to rebuild the prepared observations from scratch in a separate copy. The preparation download is approximately 2.05 GB. It includes assessment report PDFs and digital attachments. Install Poppler's `pdftotext` and `pdftoppm` first. We used Poppler 26.04.0. The additional Python packages are needed for rebuilding and importing the source archives only.

```bash
python -m pip install 'shapely>=2.1' 'scikit-image==0.26.0' 'openpyxl==3.1.5'
S=studies/wingdam/scripts
python "$S/sources.py" --download
python "$S/lidar.py" 1_3_4
python "$S/lidar.py" 3_1_2
python "$S/lidar.py"
python "$S/observations.py"
python "$S/channel.py"
python "$S/sources.py" --derived
```

The source checker uses curl when available and Python HTTPS otherwise. It validates SHA-256 hashes. For dynamic feature-service JSON it additionally accepts identical payloads after removing response timestamps and links and normalizing object key order and whitespace. It sorts daily flow features by station and date before comparing their contents, preserving measurements, geometry and quality flags. The bedrock service emits transient feature IDs. The verifier ignores these while retaining the stable bedrock unit ID, every property and all coordinates. It isolates changed downloads with the suffix `.changed` for review. PDF text extraction, rendering and numerical library versions can change regenerated bytes. Preserve the supplied prepared inputs if the archive changes. The [tested environment](../../docs/tested-constraints.txt) can be passed to pip as a constraints file on Python 3.12. [Source provenance](sources.json) lists the individual retrieval URLs and file hashes. `sources.py --all` verifies ancillary metadata and exploratory downloads if present.

The BC terrain, Freshwater Atlas, bedrock and fault products contain information licensed under the [Open Government Licence – British Columbia](https://www2.gov.bc.ca/gov/content?id=A519A56BC2BF44E4A008B33FCF527F61). The [historical hydrometric archive](https://open.canada.ca/data/en/dataset/1ee9e14d-0814-5201-a3be-705809d8ee0e) is attributed to Environment and Climate Change Canada under the [Open Government Licence – Canada](https://open.canada.ca/en/open-government-licence-canada). The [ARIS index](https://catalogue.data.gov.bc.ca/dataset/af68d1d1-b85e-4ea9-b5f3-e09fc83f3f4f) is marked access only. Assessment reports and their digital data are industry submissions. Consult the original authors and source terms before redistributing any extracts. No government endorsement is implied.

