# Flood storage on Lightning Creek at Wingdam

**Archived comparison, GoldFlow 0.2.** For the revised Zones 08 and 18 results, see the [survey update](survey_update/README.md) and [interactive comparison](../../outputs/wingdam_surveys/Survey.html). The work below uses the earlier single-size host proxy and centre-sampled terrain. The revised study reproduces these runs as controls.

[Open the persistence map](../../outputs/wingdam_cycles/Persistence.html) · [Follow 2D paths](../../outputs/wingdam_cycles/Paths.html) · [Local agreement](../../outputs/wingdam_cycles/Nearby.png) · [Burial history](../../outputs/wingdam_cycles/Burial.png) · [Print report](../../outputs/wingdam_cycles/Persistence.pdf) · [GIS layers](../../outputs/wingdam_cycles/Persistence.gpkg) · [Rerun](#reproduce-the-study)

**Around 1 km downstream, the model repeatedly retained a relatively large number of the original parcels.** The result requires a source at the upstream boundary and accessible gravel pores. Closing the pores removed every continuous resident from Zone 08. Local sampling established neither the fraction of connected openings nor any exposed fracture geometry. The calculation cannot identify a natural deposit or estimate its grade.

The earlier [one-hour experiments](README.md) used constant flow and a fixed bed. Here GoldFlow solves water over a terrain grid, carries one population of particles through successive daily flows, and changes the cover over each resting grain. Use this study for questions about persistence. All place-specific inputs and solver settings reside in the study folder.

![Two routing models compared by zone](../../outputs/wingdam_cycles/Zones.png)

## What persisted?

We divide the 2,881.26 m channel into 20 equal reporting zones, numbered from the model inlet. Distances are along the channel in EPSG:3157. Boundaries help compare runs. Water and sediment have no knowledge of them. The gauge is offset about 79 m from the line, projecting to station 987 m. Distances in this report start at the model inlet, upstream of the gauge.

We released 5,000 equal-weight parcels along the upstream boundary over 48 hours. A parcel joins the reference group only if it has **travelled and come to rest** by the end of day 2. A parcel leaves the group permanently on its next pickup, even if it settles back in the same place before the next snapshot. Cover can change without pickup. A late arrival contributes to the current stock, never to continuous residence. All numbers below are computed from the numerical runs.

| Zone | Distance from inlet | Mean retained by reach averages | Mean retained by 2D paths | Interpretation after 105 model days |
|---|---|---:|---:|---|
| **08** | 1.008–1.153 km | **74.4** | **56.1** | Ranked first and second by count. Ranked eighth by survival fraction in both. |
| **18** | 2.449–2.593 km | 55.8 | 41.1 | Smaller starting groups. About 93% stayed in each calculation. |
| **05** | 0.576–0.720 km | 16.1 | 126.25 | The largest disagreement. Many grains stop at the mathematical boundary between two triangles. |

Values are means over seeds 42026–42041. Survival is the pooled ratio of unmoved IDs to eligible IDs within each model and zone. In Zone 08 it was 73.3% with reach averages and 67.5% along individual paths. Zone 08 was in the top three by count in 16 of 16 reference runs and 15 of 16 direct runs. The respective ranges were 57–91 and 41–78. These describe Monte Carlo variation under specific choices of bed and source. They do not bound uncertainty about the creek.

The [rank table](../../outputs/wingdam_cycles/hydraulic_ranks.csv) compares cases that change hydraulics or particle routing while holding the release and open-gravel assumptions fixed. Rank uses the mean number of continuous residents over 16 seeds, ties share minimum rank and empty zones have no rank. The cases are related, so appearance counts cannot serve as probabilities. [All scenarios](../../outputs/wingdam_cycles/stability.csv) include both the mean count and the fraction of the initial group that survived. The [per-zone inventory](../../outputs/wingdam_cycles/zones.csv) uses seed 42026 for its event-day counts and labels the ensemble columns separately.

By day 105 **Zone 08 was the only zone in the top three in all 22 comparisons**. It placed first or second in all eight combinations of direct routing grid and stress treatment. At day 35 it had placed in the top three in 14 of the 22 comparisons. Zone 05 changed from 10 to 6 top-three appearances over the same interval. These are counts of model choices under one release, texture and pore-access assumption. The [bed and supply tests](#changing-the-bed-and-the-supply) show how sensitive the result is to those conditions.

### Residence versus accumulation

The following table tracks seed 42026. Both routing calculations use the same parcel sizes and release times. Subsequent histories diverge. Days 36–105 are **two hypothetical repeats**, with neither a reset nor a new release.

| End of day | Daily mean (m³/s) | Reach means, continuous | Reach means, all at rest | 2D paths, continuous | 2D paths, all at rest |
|---|---:|---:|---:|---:|---:|
| 2 · 28 April | 11.0 | 2,303 | 2,303 | 2,356 | 2,356 |
| 3 · 29 April | 21.3 | 2,262 | 2,296 | 1,380 | 2,419 |
| 18 · 14 May | 34.5 | 1,343 | 1,792 | 1,177 | 2,330 |
| 20 · 16 May | 49.3 | 1,191 | 1,669 | 1,049 | 2,139 |
| 29 · 25 May | 22.4 | 1,191 | 1,669 | 1,049 | 2,138 |
| **35 · 31 May** | 13.1 | **1,191** | 1,669 | **1,049** | 2,138 |
| 70 · repeat 1 | 13.1 | 879 | 1,428 | 843 | 1,974 |
| **105 · repeat 2** | 13.1 | **722** | 1,288 | **685** | 1,837 |

In the reach calculation 722 of 2,303 stayed continuously (31.4%). On day 105 another 566 were at rest after later movement and 3,712 had exited. The direct model kept 685 of 2,356 continuously (29.1%), with 1,152 later stops and 3,163 exits. All 5,000 are accounted for in either case. Each represents 0.0002 kg of a hypothetical 1 kg input. A fraction of an experimental release has no units of ore grade.

* **Burial matters.** In the reach example all 722 survivors had sediment cover each time the exposed grain threshold was exceeded. In the direct model 610 of 685 had such cover and 75 never faced above-threshold stress in their assigned cell. The [parcel audit](../../outputs/wingdam_cycles/survivors.csv) reports individual exposure opportunities. The [edge check](hydro2d/FACES.md) explains why the latter 75 are uncertain.
* **Some large grains stopped only briefly.** On day 3 the reach model had 712 of the 1,000 three-millimetre parcels resting on the surface of reach 41. Of these, 698 were already resting there at day 2. The 2D model had 330 there at the same time. No member of either surface group remained uninterrupted through day 105.
* **Repeat losses depend on a modelling choice.** Averaging all seeds, 1,228.1 and 1,046.8 persisted through day 35 in the two methods. Renewal of local susceptibility to scour reduced these means to 759.3 and 671.4 by day 105. Keeping the susceptibility fixed produced no further loss in either method under the identical forcing. Long-term loss rates cannot be inferred from this exercise.

[Daily reach ledger](../../outputs/wingdam_cycles/daily.csv) · [Daily 2D ledger](../../outputs/wingdam_cycles/paths/daily.csv) · [Gold sizes](../../outputs/wingdam_cycles/sizes.csv) · [Sizes on the mesh](../../outputs/wingdam_cycles/paths/sizes.csv) · [Survivor mechanisms](../../outputs/wingdam_cycles/survivor_mechanisms.csv)

### What happens to buried grains?

In the main 2D example, **48 half-millimetre parcels** travelled and stopped in Zone 08 by day 2. This was the most numerous size class at that time and place. Forty stayed through day 35, 36 through day 70 and 32 through day 105. Each of those 32 had positive gravel cover at every daily snapshot. All 16 that restarted eventually exited the study area. The chart follows each ID to its first pickup. A return to the original location would still count as a loss. See the [daily history by ID](../../outputs/wingdam_cycles/burial_history.csv). Absolute cover is a consequence of the modelled pore depth and scour assumptions.

![Cover, discharge and pickup day for each member of the half-millimetre group](../../outputs/wingdam_cycles/Burial.png)

### What happened to the accumulation left after the first spring?

Select **Track from → Day 35** to ask a different question. Which grains resting at the end of the recorded sequence stayed put through both replays? This group also includes grains that arrived during the high flows. Changing the comparison date leaves the physical simulation unchanged.

| Model, mean of 16 runs | At rest on day 35 | Stayed to day 105 | Moved and ended in original zone | Other arrivals at final zone | All at rest on day 105 |
|---|---:|---:|---:|---:|---:|
| Reach means | 1,704.6 | 1,151.5 | 5.6 | 165.2 | 1,322.3 |
| 2D paths | 2,143.3 | 1,618.9 | 45.3 | 170.0 | 1,834.1 |

**A stable inventory can hide movement.** In the reference run, Zone 08 held 126 at both dates. Of the first group, 109 stayed continuously. Seventeen left, and 17 others arrived. In the 16 runs, 82.5% of the end-of-spring group in Zone 08 stayed through both repeats with reach averages and 83.7% along 2D paths. Zone 18 kept 95.7% and 96.0%. This tests a later cohort under the same uncalibrated assumptions. Percentages compare pooled counts. The table rounds each column separately.

The [turnover table](../../outputs/wingdam_cycles/turnover.csv) and [individual trials](../../outputs/wingdam_cycles/turnover_trials.csv) cover all six date pairs between days 2, 35, 70 and 105. In each zone the starting count is continuous + reworked + departed. The ending count is continuous + reworked + arrived. Reworked means that a parcel moved at least once but finished in the original zone. It need not have left that zone. Arrivals are new to the zone since the selected date. They do not represent new material introduced into the experiment. The same identities hold for the mass columns.

**The position of the reporting boundary matters.** Shifting the original zones by half their length and keeping only complete windows puts 0.936–1.080 km first in the reach calculation (88.9 continuous residents) and second for 2D paths (60.8) from day 2 to day 105. This overlaps Zones 07 and 08. A [moving-window check](../../outputs/wingdam_cycles/windows.csv) at 100, 144, 200 and 250 m widths likewise places the largest reach counts around 1 km. The direct-route maxima still include the bend near 612 m. Overlapping windows are highly correlated. Their 1 m spacing conveys no corresponding accuracy in the field.

### Did another spring give the same result?

[Compare the two recorded springs](../../outputs/wingdam_cycles/Springs.png) · [Zone means](../../outputs/wingdam_cycles/spring_summary.csv) · [Paired trials](../../outputs/wingdam_cycles/spring_trials.csv)

We ran **two separate 28-day experiments** on the main grid with the same release schedule and grain classes for each seed. The 1938 experiment starts a new population on 18 May. The 1939 comparison uses the first 28 days from 27 April. The windows end on 14 June 1938 and 24 May 1939. The latter excludes the third crest. All 27 different daily means for the earlier window have their own water solutions. The matching seeds control the release, while the exposure histories depend on flow. The station record has a gap between windows. No material is carried across that gap.

| Window and peak daily mean | Mean day-2 group in Zone 08 | Mean still there on day 28 | Rank in 20 zones | Fraction still in Zone 18 |
|---|---:|---:|---:|---:|
| 1938 · 22.5 m³/s · reach means | 119.4 | 118.3 | 2 | 99.9% |
| 1938 · 22.5 m³/s · 2D paths | 88.0 | 77.0 | 4 | 99.6% |
| 1939 · 49.3 m³/s · reach means | 101.5 | 93.2 | 3 | 97.3% |
| 1939 · 49.3 m³/s · 2D paths | 83.0 | 69.3 | 4 | 96.8% |

Zone 08 ranked in the first four in all four comparisons. The fraction in the last column uses Zone 18's own starting group. The higher peak in 1939 coincided with differences in release-day discharge, timing and starting locations. The contrast cannot isolate a causal effect of peak flow. Both experiments use the same 2024 terrain and share the same uncertainties. Neither compares the prediction with recovered grains.

## Evidence and assumptions

| Input | Evidence | How it enters the experiment |
|---|---|---|
| Topography | June 2024 [GeoBC LiDAR](https://catalogue.data.gov.bc.ca/dataset/d08b2795-d192-4377-8056-eccef50296e6) and BC Freshwater Atlas | The 1 m DEM supplies elevations in CGVD2013. The refined channel trace provides 193 reporting reaches. Submerged terrain remains uncertain. See [terrain audit](hydro2d/TERRAIN.md). |
| Discharge | [Water Survey of Canada 08KE004](https://api.weather.gc.ca/collections/hydrometric-daily-mean/items?STATION_NUMBER=08KE004&limit=1000&f=json) | Use the discontinued station's daily means. Apply one measured discharge to the study corridor, with no tributary inflow or withdrawal. See [record audit](flood_evidence/README.md). |
| Active bed | [BC ARIS 40787](https://apps.nrs.gov.bc.ca/pub/aris/Detail/40787), 2021 stream workbook | Five bar sites and one vegetation trap. Each recorded no exposed rock. Sediment classes inform the [texture scenarios](bed_evidence/README.md). One site, 59503, projects to 1,125 m in Zone 08. |
| Gold evidence | [Field descriptions and settling experiments](bed_evidence/GOLD.md) | Visible gold in test pans at the six sites, with possible contamination flags and no measured size distribution or local flux. No assay or pan count enters a source, ranking or model fit. |
| Subsurface | [Mapped geology, drill records and geophysical profiles](README.md) | Context for the [geological section](../../outputs/wingdam_lightning/section.html). Buried historical channels, contacts in boreholes and magnetic anomalies cannot establish where modern grains encounter exposed slots. |
| Release | Controlled input | One upstream cohort, 1,000 parcels per diameter (0.05, 0.1, 0.5, 1 and 3 mm), density 19,320 kg/m³, settling-speed multiplier 0.8. Equal mass per size class is an experimental choice. Actual source locations, abundance, shapes and natural alloy densities are unknown. |

The prepared data, raw retrieval URLs, attribution and source hashes are in the [main manifest](sources.json), [supplemental evidence](bed_evidence/sources.json) and [run manifest](../../outputs/wingdam_cycles/input_sha256.json). The modelling combines data from different decades. It reconstructs neither the 1939 bed nor a modern flood forecast.

### Which floods?

The archive has 337 daily records from parts of 1938, 1939 and 1940. From 27 April to 31 May 1939 there are 35 consecutive daily means, including six flagged agency estimates. The three daily crests on 29 April, 16 May and 25 May reach 21.3, 49.3 and 22.4 m³/s. The final two belong to one continuous period above the pooled 90th percentile of 13.68 m³/s. This is evidence for three rises in two high-flow intervals. The record cannot establish independent overbank floods, bankfull stage, return periods or subdaily extremes.

The calendar starts over twice for a repeated-stress test. The 13.1 to 7.99 m³/s return at each block boundary is imposed. Ranks controlling local scour normally persist at each stop. In the renewed scenario we redraw them on the first rising day of each repeated block (days 37 and 72), retaining the same particle IDs, bed datum and restart histories. A more frequent test renews them on days 17 and 29 of block one and days 2, 17 and 29 in each repeat. Neither rule was measured locally.

A separate experiment uses a continuous, unflagged 18 May–14 June 1938 window. It starts with a fresh release on the same modern terrain. Compare the first 28 days of each season. The [gauge has gaps](https://wateroffice.ec.gc.ca/report/data_availability_e.html?parameter_type=Flow&station=08KE004&type=historical), so the calculation never connects the two springs.

**Sensitivity to estimates.** We also replaced each flagged interval by the previous unflagged flow in one control and the following unflagged flow in another. Five of the six values actually changed. With 16 matched releases the 2D mean through day 105 changed from 671.4 to 670.1 and 669.5. The reach mean stayed at 759.3. Zone 08 kept ranks 1 and 2. The [two additional schedules](flood_evidence/ESTIMATES.md) leave the recorded crests unchanged. They test the flagged intervals only and give no bounds on missing flood peaks.

### Water and particle motion

[ANUGA 4.2.0](https://anuga.readthedocs.io/en/stable/) solves the depth-averaged shallow-water equations with wetting and drying. We evaluated [Delft3D](https://github.com/Deltares/Delft3D) and selected ANUGA because its native Python interface runs the unstructured flow grid and supplies fields to GoldFlow on the available machine. There was no Delft3D run. Neither solver could recover absent channel or sediment observations.

The main solve uses 45,018 triangles, Manning n of 0.045 s/m^(1/3), an upstream flow source and an estimated normal stage at the outlet. A steady solution is computed for each distinct daily mean, with adaptive time integration and water balance checks. This approximation neglects flood-wave travel, ice, backwater from unmodelled structures and erosion of the terrain. At the first crest the median overlap between the simulated wet span and mapped Freshwater Atlas width was 58% across 182 paired sections. Those pairs fall in nine zones. **Neither Zone 08 nor Zone 18 has a paired width.** Zone 05 has five, with median overlap 34.6%. The mapped water edge has no synchronized stage. See [width checks](hydro2d/WET_WIDTHS.md) and [flume verification](hydro2d/BENCHMARK.md).

**Reach means** average the already computed local stresses, depths and speeds using forward flow weights. Particles travel along the channel. **2D paths** reconstruct locally balanced face discharges from triangle momenta and use those directions to follow individual particles across the mesh. The local solver fields set speed, pickup and settling. This alternative omits lateral dispersion and unresolved turbulence. Dry or disconnected particles stay put and preserve their cover until reconnection. Both methods use a centred 150 m average to drive host-gravel scour. Short steps between particle events resolve within-day stops and pickups. See [water equations and coupling](hydro2d/README.md) and [particle physics](../../docs/TRANSPORT.md).

### Storage and re-exposure

We estimate a coarse framework median from the reported pebble and cobble proportions using log-uniform sizes within 4–64 and 64–256 mm. Log-linear interpolation along the creek gives 64–90.5 mm. The nearest site's value extends beyond the sample range for 43 of 193 reach centres. The authors did not specify a mass, area or volume basis for their field estimates. This proxy has no status as a measured sieve curve. Including smaller mineral fractions gives a different 16–40.3 mm range.

At every physical stop we sample a local scour rank and test whether the grain could pass through a void between touching spheres. The open reference allows all geometrically passable voids and a single layer of penetration. Neither the connected fraction nor penetration depth is known. An exponential scour distribution based on published gravel-channel measurements is applied as a reversible envelope. Rising flow can remove cover. Falling flow can replace it. Only an exposed grain above its threshold can restart. Sediment supply is implicit. No gravel continuity or change in long-term bed elevation is solved. See [storage equations](../../docs/BED_STORAGE.md) and [scientific references](../../docs/BED_REFERENCES.md).

**Actual bedrock capture remains disabled at Wingdam.** We found no mapped modern slot with known access, free aperture, depth and hydraulic protection. The reusable model can accept such measurements. The [bedrock screen](../../outputs/wingdam_cycles/rock_screen.csv) instead asks how much stress reduction a grain already fitted below a lip would need to stay below its threshold, ignoring additional rolling resistance. Across the 193 reaches the median required reduction is 69.4% for 3 mm and 92.2% for 1 mm. The [conditional sweep](../../outputs/wingdam_cycles/conditional_slots.csv) integrates the escape rate over the sequence and repeats for each possible stress transmission in 0.5 percentage-point steps. It assumes an exposed, already occupied slot at each tested reach. It provides no probability of finding a slot or capturing a grain.

The [local shelter calculation](hydro2d/SHELTER.md) uses the peak over each cell's full discharge series. Of 116,185 m² connected at least once, 57,104 m² remained connected at all 29 discharges. About 21% of that smaller area had its highest shear below the highest discharge. In Zone 08 a 3 mm grain already fitted in a bare slot with no added rolling resistance would need a median **64.6% reduction in shear** to prevent pickup. The middle 80% of screened area needed 19.7–76.6%. With linear shear at triangle centres the median was 63.0%. This screen weights area and excludes intermittently wet cells. It does not assign a probability of fracture occurrence. See the [11,141 triangles](../../outputs/wingdam_cycles/slot_cells.csv) and [area quantiles](../../outputs/wingdam_cycles/slot_zones.csv).

A [laboratory check](bed_evidence/ROCK_ANALOGUE.md) uses published tilt experiments with gravel on a replica rock surface. Incorporating lift into the rolling criterion reproduces the companion force-model values closely. Those gravel measurements provide an independent check on the mechanics alone. We assigned none of their angles or lift parameters to the creek.

## How sensitive are the apparent zones?

### Changing the bed and the supply

| Experiment, 16 seeds each | Reach means, day 105 | 2D paths, day 105 |
|---|---:|---:|
| All geometrically passable openings accessible | 759.3 | 671.4 |
| One quarter accessible | 281.7 | 323.5 |
| No accessible gravel openings | 0 | 134.9 |
| Include mineral fines in the size estimate | 230.1 | 302.1 |
| Keep the same scour ranks through repeats | 1,228.1 | 1,046.8 |

Each entry counts the mean number of continuously resting parcels from that model's own day-2 cohort. Changing the bed also changes which grains arrive there. With closed pores, all the direct survivors were in Zone 05. They require careful examination of the local routing assumptions.

* **Supply.** Distributing the source among all 193 reach starts reduced the mean eligible population in Zone 08 from 101.5 to 53.3 and the remaining count from 74.4 to 35.3. Survival changed from 73.3% to 66.3%. Its rank fell to ninth. This alternative uses equal probabilities per reach, and the same seed numbers. The source draw changes the random sequence, so individual IDs cannot be paired between these two experiments.
* **Sediment.** Including sand and smaller mineral fractions left an average 98.4 eligible in Zone 08 but only 3.6 continuous (3.6%, rank 15). Direct paths with fines left 2.3, also rank 15. The scour model reached its upper stress limit in 76.9% of the reach-day combinations with fines, versus 2.2% in the reference. This case shows poor transferability of the assumptions at high gravel mobility.
* **Drag.** Two [skin-friction comparisons](scripts/partition.py) use grain roughness nᵍ = D₅₀^(1/6) / A with D₅₀ in metres. Coefficients A = 25.6 (Strickler) and 20 (Li and Liu) follow [USACE, Table 2-6](https://www.hec.usace.army.mil/software/hec-ras/documentation/HEC-RAS%202D%20Sediment%20Technical%20Reference%20Manual-v6.4.1.pdf#page=30). At fixed depth and speed we approximate the grain share by min(1, (nᵍ / 0.045)²). Only gold mobility, stopping and pickup use that share. Turbulent suspension and the empirical scour distribution retain total stress. Strickler gives 30–34% and leaves all 1,000 of the 3 mm class at the inlet without travelling. Li and Liu gives 49–55% and all eventually move. The two mean continuous counts across all sizes were 584.4 and 782.5. This partition is an assumption, with no field estimate at Wingdam.
* **Grain properties.** The 96 [settling trials](../../outputs/wingdam_cycles/settling.csv) compare the reference settling law and measured speeds for selected natural placer grains in clear water. For the 0.297 mm laboratory groups, 0.089 and 0.179 m/s gave mean day-105 counts of 129.7 and 224.8 per 1,000, respectively. Nominal projected size, thickness and settling speed differ from equivalent spherical diameter. See [transfer limits](bed_evidence/GOLD.md).

### How much does one field site influence the map?

We removed each of the six [field descriptions](bed_evidence/README.md) in turn, rebuilt the gravel-size profile, and kept the same main-grid hydraulics and release design. Only three omissions changed a reach value. Those changes required 96 additional runs. For the other three, the reference profiles and results are identical.

| Site omitted | Reach medians changed | Zone 08 continuous, reach means | Zone 08 continuous, 2D paths |
|---|---:|---:|---:|
| None | 0 | 74.4 · rank 1 | 56.1 · rank 2 |
| 48298 | 75 | 81.8 · rank 3 | 55.6 · rank 4 |
| 59503, within Zone 08 | 72 | 86.8 · rank 1 | 63.3 · rank 2 |
| 59504 | 63 | 77.3 · rank 1 | 56.7 · rank 2 |

Counts are 16-seed means through day 105. Removing the observation inside Zone 08 did not remove the concentration. Omitting the upstream site changed the relative ranking more. This test measures the influence of individual records on the chosen interpolation. It cannot correct sampling bias or validate the assumed pore connectivity. See [input changes](../../outputs/wingdam_cycles/site_profiles.csv) and [all zones](../../outputs/wingdam_cycles/site_influence.csv).

### Grid and bend checks

The first crest is close to a threshold. Reach 41 begins at 612.2 m. Its forward-weighted mean shear was 29.079 Pa versus a critical 29.442 Pa for 3 mm gold. Cells above threshold carried 46.5% of the forward momentum-area weight. This statistic is a flow proxy. It does not measure the proportion of gold able to pass. Even the convention for assigning centroids that project to a bend vertex matters. Assigning such ties upstream instead of downstream gives 29.504 Pa, which changes the threshold decision. See [bend allocation](../../outputs/wingdam_cycles/flow/bend_bins.csv).

| Water grid | Triangles | Mean shear in reach 41 at first crest (Pa) | Coarse parcels downstream of reach 41 at end of first crest, 2D paths |
|---|---:|---:|---:|
| Coarser | 22,811 | 22.55 | 0 |
| Main | 45,018 | 29.08 | 91.9 |
| Finer | 88,910 | 27.42 | 209.2 |
| Main with bed lowering up to 0.30 m | 45,018 | 27.81 | 195.7 |

Each row uses the 16 seeds and 1,000 three-millimetre parcels per release. The reach-average approach had zero beyond reach 41 in each case. The [first-crest comparison](../../outputs/wingdam_cycles/flow/first_crest_summary.csv) tests the full route to this bend. A connected high-stress band within the bend alone cannot establish passage from upstream.

In the direct reference, **108 of 123** day-105 residents in Zone 05 were on triangle edges. The 75 residents that never encountered above-threshold stress occupied four receiving cells. The [fixed-position test](hydro2d/FACES.md) holds those coordinates fixed and compares stress under 29 discharges on each grid. This is a check on possible pickup. A separate run shared stress across wet edges before routing. Its Zone 05 mean increased to 154.9. Smoothing alone cannot resolve this discrepancy.

We also reran complete trajectories with the threshold crossing allowed **inside** a triangle. In this [continuous-shear calculation](hydro2d/README.md#moving-the-threshold-off-cell-edges), the same water solutions produced 55 continuous residents in Zone 05 for seed 42026, none on an edge. The 16-seed mean fell from 126.25 to 53.31. Zone 08 rose from 56.06 to 62.25. The two rules can place particles on different lines even with the same water and terrain. The change is large enough to affect which part of the creek ranks first.

![Cell edges and the continuous stress field on the same bend](../../outputs/wingdam_cycles/Contours.png)

![Routing and water grid comparisons for the 105-day experiment](../../outputs/wingdam_cycles/Grids.png)

In Zone 08, zero of 60 direct reference survivors were on an edge, and the grains occupied 55 different cells. The absence of that particular artefact cannot resolve the sensitivity to supply and sediment. No test established a precise boundary for a natural accumulation.

### Do the same locations retain parcels across grids?

![Nearby residents through the observed flows and two repeats](../../outputs/wingdam_cycles/Nearby.png)

The [spatial comparison](scripts/neighbourhoods.py) counts how many members of the original resting population remained **at the same place** within a circle. At each fixed E,N location, for each of four water grids and two stress treatments, sum the number of continuously resident IDs within the radius and divide by 16 releases. The maps show the smallest of the eight means, using the same radius in every model. The maximum gives a second comparison. Different models can supply the minimum at adjacent points. Neither statistic identifies a common set of IDs across runs or a physical limit on gold.

We chose 25 m as a practical search radius near the 25.47 m median mapped width across the 182 paired interior sections. Neither this choice nor the mapped width defines a trap size. Repeat with half and twice that radius. The [centreline profiles](../../outputs/wingdam_cycles/nearby_stations.csv) use 580 uniformly spaced circle centres, approximately 5 m apart. Average the local minimum over 29 centres per zone, then rank those averages, excluding zeros. See the [results by radius](../../outputs/wingdam_cycles/nearby_zones.csv). Counts can include neighbours across a zone boundary or around a tight bend. Overlapping circles must never be added. At the ends of the domain, counts have no contribution from outside the model.

On day 105, Zone 08 ranked first at all three radii. Its averages of the local minimum were 6.95, 15.48 and 31.66 parcels per circle at 12.5, 25 and 50 m respectively. Zone 18 ranked second, third and third. Zone 05 ranked sixteenth, thirteenth and tenth. At 25 m in Zone 05, the average minimum was 7.02 and the average maximum was 52.72. In Zone 08 the corresponding values were 15.48 and 23.05. The smaller spread helps distinguish agreement over a stretch from a sharp peak that appears on only some grids.

The [GeoTIFF](../../outputs/wingdam_cycles/Nearby.tif) samples circles centred on a separate 5 m lattice registered to the DEM. Band names give day, radius in metres and case. For example, `d105_r25m_minimum` is the smallest of the eight mean counts. A value of −1 denotes no eligible day-2 parcel within the radius in any model. Zero is a supported comparison with zero residents in that band. The raster is a moving count, with no units of concentration. The 5 m spacing measures sampling density. It gives no estimate of positional accuracy. The `residents.npz` files in the eight 2D result folders store seed, ID, day-2 coordinates, station, diameter and residence flags for independent calculations.

## Inspect the results

The viewer gives each selected zone's centreline midpoint as latitude, longitude in WGS84. The [GeoJSON line layer](../../outputs/wingdam_cycles/zones.geojson) uses standard longitude, latitude order and includes the complete 20 segments. The properties `reach`, `cell` and `linear` prefix the count and survival columns for the three main-grid calculations. The mean is the continuous count across 16 releases and the fraction uses the pooled eligible group for each zone. The coordinates locate the reporting geometry. They do not identify surveyed concentrations or imply metre-scale accuracy.

Open [Persistence.html](../../outputs/wingdam_cycles/Persistence.html) locally. It starts after the last repeat. Both web views work offline. Keep the companion files in the same folder.

1. Select **1939 record** to compare the first 35 days with **Repeat 1** and **Repeat 2**. Scrub the daily graph or press Play. Hollow points are agency estimates. Counts labelled “Stayed” follow the same IDs. Amber shows other resting parcels. Choose a size and switch between **Reach means** and **2D paths**. The map shows seed 42026. Change **Track from** to Day 35 to follow the deposits left after the first spring. The scale can change with day and size.
2. Select a label on the map or a bar to inspect a zone. The map selector includes survival of the eligible group and all current resting parcels. A grey zone in the survival layer has no denominator. Daily event counts can exceed the number of grains because one ID can land more than once.
3. Open **2D flow** to inspect the water surface, speed, depth and bed shear. The cross-section includes the paired width coverage for this zone and discharge. Use **Inspect cells** near the bend for the 3 mm threshold layer. Drag, zoom or use the arrow keys. These are solver outputs, with underlying unrounded values used to classify threshold exceedance.
4. **Sensitivity** compares means and seed ranges. Choose the ranking layer to count appearances among the top three zones over the hydraulic tests. Expand **Leave one sample out** or inspect the effects of the six estimated flows. Select **Compare 2D locations** and a radius for the spatial check. **Bedrock** tests the required shelter of a pre-fitted grain. Switch between the two local shear treatments and the strongest reach in each zone. Expand **How long could a fitted grain stay?** for the separate reach-averaged survival estimate. The six field markers show recorded site descriptions.
5. Open [Paths.html](../../outputs/wingdam_cycles/Paths.html) to inspect the simulated positions of all 5,000 direct-route IDs at daily boundaries or play individual journeys. The motion example uses the first four IDs of each size class. Times are in the simulation clock. Lines follow logged cell crossings. They need no interpolation between distant daily endpoints.

For analysis in QGIS open [Persistence.gpkg](../../outputs/wingdam_cycles/Persistence.gpkg) with [the DEM](derived/elevation.tif) and the three [crest rasters](../../outputs/wingdam_cycles/flow/). Use EPSG:3157. Select `inventory_changes` for turnover by zone, `edge_checks_d105` for boundary artefacts, `width_comparison` for map support and `scenario_ranks` for individual model results. Filter by day, discharge or scenario before mapping overlapping features. Keep the observation layers separate from simulated reach counts, resident points and sample routes. The direct coordinates are model positions, with no surveyed gold locations. Trajectory files are NumPy arrays (time × ID) in [the results folder](../../outputs/wingdam_cycles/) and its [paths subfolder](../../outputs/wingdam_cycles/paths/). The ledger uses one-based days, one-based zones and zero-based reach, cell and parcel identifiers. State definitions and array units are in [the storage notes](../../docs/BED_STORAGE.md).

## Reproduce the study

Run these commands from the repository root with Python 3.12. All five simulations use the prepared local files. The CLI creates a new output directory if the requested one is occupied. The analytical scripts below rebuild the named study products in place. Preserve a copy of the results if comparing versions.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[test,gis,report]'
goldflow cycles --config studies/wingdam/cycles.yaml --output outputs/replay_1939
goldflow cycles --config studies/wingdam/control1938.yaml --output outputs/replay_1938
goldflow cycles --config studies/wingdam/cycles.yaml --cells outputs/wingdam_cycles/flow/cells.npz --output outputs/replay_paths
goldflow cycles --config studies/wingdam/cycles.yaml --cells outputs/wingdam_cycles/flow/cells.npz --linear-stress --output outputs/replay_linear
goldflow cycles --config studies/wingdam/control1938.yaml --cells outputs/wingdam_cycles/flow/control1938_cells.npz --output outputs/replay_1938_paths
pytest -q
```

Tests requiring ANUGA skip unless the optional `hydro2d` extra is installed. All five commands replay individual experiments with existing hydraulic fields. To recompute those fields, [rebuild the water library](hydro2d/README.md#rebuilding-the-water-library) with the optional `hydro2d` extra. That is the slow step. The supplied archive supports the following offline reproduction without installing the water solver. Limit thread counts if running on a laptop.

```bash
cd studies/wingdam
export OMP_NUM_THREADS=1
python scripts/sources.py --derived
python flood_evidence/check.py
python scripts/bed_profile.py
python bed_evidence/rock_pivots.py
python scripts/floods.py --base rectangular --reference-only
python scripts/floods.py
python hydro2d/routes.py
python hydro2d/path_controls.py
python hydro2d/path_controls.py --grid coarse
python hydro2d/path_controls.py --grid fine
python hydro2d/path_controls.py --grid cut
python hydro2d/path_controls.py --linear
python hydro2d/path_controls.py --grid coarse --linear
python hydro2d/path_controls.py --grid fine --linear
python hydro2d/path_controls.py --grid cut --linear
python hydro2d/refinement.py
python bed_evidence/settling.py
python scripts/partition.py
python scripts/springs.py
python scripts/site_influence.py
python scripts/gauge_controls.py
python scripts/slot_cells.py
python scripts/cover.py
python scripts/neighbourhoods.py
python scripts/nearby_figure.py
python scripts/face_audit.py
python scripts/turnover.py --recompute
python scripts/stability.py
python hydro2d/wet_widths.py
python scripts/flow_rasters.py
python scripts/crest_figure.py
python scripts/zones_figure.py
python scripts/grid_figure.py
python scripts/contours.py
python scripts/flood_gis.py
python scripts/paths.py
python scripts/persistence.py
python scripts/cycle_report.py
python scripts/validate_cycles.py
python scripts/gauge_controls.py --check
python scripts/check_paths.py
python scripts/check_comparisons.py
```

The [study settings](cycles.yaml) refer to [the base configuration](wingdam.yaml). The daily model reads the base terrain, ordered network, particle size, density, mass, source and random seed. Its own release and daily durations override the base one-hour clock. The historical low-flow sweeps and four-hour control in [the original study](README.md) remain separate. [Validation](../../VALIDATION.md) describes independent checks and [the tested versions](../../docs/tested-constraints.txt) can be used as constraints on a compatible system.

## Another site

The GoldFlow engine uses SI units and has no named sites. The current daily runner requires one ordered main stem. Copy the two example YAML files into the new study directory and point all paths at the new observations. Do not reuse the old reach fields, coordinates, source or grain parameters.

1. Prepare a projected DEM in metres and a connected, downstream-ordered reach CSV in the same CRS. Use the [main configuration](../../README.md) to set real mode and the local elevation, route and particle properties. Validate the outlet and vertical datum.
2. Supply a daily CSV with `station,date,q_m3_s,flag`. Use ISO dates and preserve estimate flags. Pick an uninterrupted period and a reference date after release. Missing or duplicate days fail the run. Never repeat a hydrograph unless explicitly testing that scenario.
3. Supply one row per zero-based reach with `reach,host_d50_m,evidence`, where the last column explains survey support or the assumed model. Specify `open_fraction`, `layers` and any scour averaging length. Use an empty pocket list until supported. For a mapped effective slot population, supply reach, opening_fraction, aperture_m, depth_m, mantle_m, shear_fraction and evidence. Optional paired angles and lift are described in [the storage contract](../../docs/BED_STORAGE.md).
4. To import reach fields set `hydraulic_file` to a table with one row per discharge and reach, and columns `discharge_m3_s,reach,x0,y0,x1,y1,depth_m,velocity_m_s,shear_pa`. Project another solver's wet cells using the [aggregation interface](../../src/goldflow/hydrology/unstructured.py). Coordinates and discharge must match the network. Leaving this setting absent explicitly selects rectangular normal flow. A configured missing file or missing discharge fails.
5. Run `goldflow cycles --config path/to/cycles.yaml`. For direct paths, add `--cells water.npz` with a [site-specific water archive](hydro2d/README.md#water-archive-contract), inlet and outlet cuts and calibrated boundary conditions. This requires an upstream release. For surveyed fracture polygons, leave the reach pocket list empty and supply [`--slots survey.geojson`](../../docs/BED_STORAGE.md#using-a-survey-in-two-dimensions). The scripts that make these maps are specific to the chosen dates, grid and 20 reporting zones. Adapt them in the new study directory.

Before interpretation, measure submerged cross-sections, stage and velocity at several discharges, grain-size distributions, penetration and pore connectivity. Locate accessible fractures, survey cover and resurvey after high flows. Independent recovery of tracers or gold of known shape, size and supply is needed to test the transport model. Do not use the maps to infer discovery, recoverable mass or commercial value.
