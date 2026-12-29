# Lightning Creek near Wingdam • Survey update

[Open the ordered replay](../../../outputs/wingdam_surveys/Survey.html#sequence) · [Test the channel and gravel](../../../outputs/wingdam_surveys/Survey.html#beds) · [Compare map scales](../../../outputs/wingdam_surveys/Survey.html#field-scales) · [Limit gravel access](../../../outputs/wingdam_surveys/Survey.html#access) · [Read a cross-section](../../../outputs/wingdam_surveys/Survey.html#sections) · [Inspect the field evidence](../../../outputs/wingdam_surveys/Survey.html#field-evidence) · [Video](../../../outputs/wingdam_surveys/Replay.mp4) · [Print report](../../../outputs/wingdam_surveys/Survey.pdf)

## Findings

The available observations support **gravel storage as a scenario**. The public records reviewed do not establish the depth of water or an accessible bedrock fracture on either modern stream segment. The model therefore uses no mapped bedrock traps. It tests what happens if hypothetical gold reaches gaps in the gravel, remains under cover and can restart when the cover is removed.

The reference comparison uses one upstream release, continuous shear within triangular cells, a coarse gravel framework and the 2024 topographic surface averaged over each cell. The first 48 hours define who can enter the comparison. A parcel must have moved and come to rest by the end of day 2. Its first subsequent pickup ends its continuous residence, including a grain that settles back at the same place later that day. This is stricter than counting all grains present on the final day.

| Ordered windows | Eligible at day 2 | After 1938 | After 1939 | After 1940 | Retained | Rank by final count among 20 |
|---|---:|---:|---:|---:|---:|---:|
| Zone 08 | 1,404 | 1,284 | 1,130 | 1,130 | 80.5% | 3 |
| Zone 18 | 845 | 806 | 760 | 760 | 89.9% | 9 |

Counts pool 16 independent random seeds, with 5,000 representative parcels per release across the entire creek. The web map shows means per release. At day 105, Zone 08 held 70.625 parcels on average and Zone 18 held 47.50. Counting all stopped parcels including later arrivals instead gives 98.25 and 72.06. Each run uses the same hypothetical 1 kg total for mass accounting. None of these measures gives a concentration, natural abundance or recoverable mass.

The first signal is **more persistent arrivals in Zone 08**. The second is **a higher fraction retained in Zone 18 under the coarse gravel assumption**. Those statements have different denominators. When the model lets finer material affect the scour threshold, both retention rates fall and the difference nearly disappears on the LiDAR surface. See the [six-bed comparison](../../../outputs/wingdam_surveys/Beds.png), [complete daily-window results](../../../outputs/wingdam_surveys/crossed/summary.csv) and [release-level differences](../../../outputs/wingdam_surveys/crossed/differences.csv).

### Which results survive changes to the channel and gravel?

The [six treatments](../../../outputs/wingdam_surveys/Survey.html#field-beds) use identical gauge forcing and the same 16 release seeds. Grain trajectories can diverge from the start. Each entry below gives the **mean number still continuously held on day 105** and the **percentage of qualifying day-2 stops**. The first row is the reference case.

| Surface | Sediment treatment | Zone 08 | Zone 18 |
|---|---|---:|---:|
| LiDAR | Coarse gravel only | 70.63 · 80.5% | 47.50 · 89.9% |
| LiDAR | Fines block entry | 60.31 · 80.4% | 39.88 · 89.1% |
| LiDAR | Fines also affect scour | 32.13 · 42.6% | 19.38 · 43.2% |
| Profile test | Coarse gravel only | 69.69 · 79.8% | 39.69 · 87.3% |
| Profile test | Fines block entry | 55.88 · 80.6% | 33.38 · 88.0% |
| Profile test | Fines also affect scour | 29.38 · 41.6% | 19.00 · 48.0% |

**Counts are more consistent than percentages.** Zone 08 held an average of 10.38 to 30.00 more parcels than Zone 18 across the six cases. All six paired 95% resampling intervals for the count difference exclude zero. The fraction surviving was higher in Zone 18 in each point estimate. Under the LiDAR surface with fines affecting scour, the difference was only 0.56 percentage points in favour of 18. Its interval extends from –2.87 to +3.93 points. On the profile surface with the same gravel rule the gap is 6.43 points with an interval from +1.22 to +11.88. These intervals resample the 16 full release pairs 20,000 times. They describe simulation noise within each case. Unknown bed geometry, gravel structure and source conditions add uncertainty outside these intervals.

The smaller 1940 window removed no further residents from the two zones in the reference run. When fines affect scour, a further 15 of 529 and 43 of 353 restarted on the LiDAR surface in 08 and 18. On the profile surface, 20 of 490 and 52 of 356 restarted. A result of no further loss depends on the assumed bed.

### Can the grains actually enter the gravel?

This is the largest unresolved control in these tests. [Nixon’s 1941 field account, PDF p. 7](https://propertyfile.gov.bc.ca/reports/PF014812.pdf#page=7) describes possible silt sealing and little seepage through the creek bed. The same account appears in [Crowhurst’s 1974 compilation, PDF pp. 17–18](https://propertyfile.gov.bc.ca/reports/PF860540.pdf#page=17). We counted it once. It describes hydraulic leakage at the creek scale. It supplies neither an opening measurement in either zone nor a particle entry probability. [Source details and checksums](water/README.md#possible-sealing-of-the-bed) preserve that distinction.

The [gravel access test](../../../outputs/wingdam_surveys/Access.png) multiplies the calculated probability of entering a pore at a landing by 0, 0.25, 0.50, 0.75 or 1 everywhere along the route. The steps cover a range of possible behaviours. They have no field weights. Full access still requires a small enough grain and a suitable landing. In this test only the entry multiplier changes. Flow and the scour law stay fixed on each surface. The two full-access cases reuse the coarse-gravel runs above. Each of the eight additional cases starts fresh in 1938. The [interactive example](../../../outputs/wingdam_surveys/Survey.html#access) opens at 25% on the LiDAR surface.

| Entry multiplier | LiDAR · Zone 08 | LiDAR · Zone 18 | Profile · Zone 08 | Profile · Zone 18 |
|---|---:|---:|---:|---:|
| Closed | 0 | 0 | 0 | 0 |
| 25% | 22.88 | 22.25 | 22.81 | 18.38 |
| 50% | 41.13 | 34.06 | 41.06 | 30.19 |
| 75% | 60.31 | 42.00 | 53.19 | 35.88 |
| Full | 70.63 | 47.50 | 69.69 | 39.69 |

Values are mean numbers held continuously through day 105. With 25% access, the 08 minus 18 difference on the LiDAR surface is **0.625 parcels per release** with a paired resampling interval of **–3.56 to +4.81**. On the profile test the gap is 4.44 with an interval of +2.19 to +6.56. With access closed on the LiDAR surface there were only nine eligible stops in Zone 08 and one in 18 across all seeds. All restarted by day 35. On the other surface there were no qualifying stops in either zone and therefore no retention percentage. The fraction of parcels exiting the downstream end of the creek segment rose from 56.9% to 85.1% of the entire release on the LiDAR surface as access went from full to closed. [Counts and exits](../../../outputs/wingdam_surveys/access/summary.csv) and [paired differences](../../../outputs/wingdam_surveys/access/differences.csv) are available separately.

### Where did the parcels stay?

The [along-channel chart](../../../outputs/wingdam_surveys/Quarters.png) and [quarter counts](../../../outputs/wingdam_surveys/crossed/quarters.csv) give more useful spatial resolution than a single point. Across all six tests, **58.3–64.5%** of the final residents in Zone 08 were in its upstream half (about 1,008–1,080 m). **56.1–63.2%** of those in Zone 18 were in its downstream half (about 2,521–2,593 m). Moving the divider 5 m either way while keeping the outer boundaries fixed gave 54.7–68.2% and 53.7–65.5% respectively. The [midpoint tests](../../../outputs/wingdam_surveys/crossed/halves.csv) also include 10 m shifts.

Some of this pattern was already present at the start. The upstream half of Zone 08 had 844 of 1,404 initial stops (60.1%) and 698 of 1,130 final residents (61.8%). In Zone 18 the downstream half had 465 of 845 initial stops (55.0%) and 428 of 760 final residents (56.3%). These are the reference counts. Select **Halves** in the replay to follow the split through time. *Stayed* divides the number held by that half’s own starting count. *Share* divides the same numerator by the total still held anywhere in the zone.

In the reference run 82.7% of the starting stops in the upstream half of Zone 08 stayed, compared with 77.1% in the downstream half. The corresponding rates in Zone 18 were 87.4% and 92.0%. In the profile test with fines affecting scour, the Zone 08 rates reverse to 40.4% and 43.4%. The paired interval for the upstream-minus-downstream gap then spans –9.6 to +4.1 points. A larger number of persistent stops is insufficient to infer a stronger local trap.

Adding the six partial-access runs to the original six cases preserves the direction. In the [combined comparison](../../../outputs/wingdam_surveys/Scales.png), **57.1–66.6%** of the Zone 08 residents are upstream of the midpoint and **55.3–63.2%** of the Zone 18 residents are downstream. The [expanded midpoint test](../../../outputs/wingdam_surveys/access/halves.csv) spans 54.4–68.2% and 51.7–65.5% with a 5 m shift. The two fully closed cases had no survivors in those zones and therefore no spatial share to plot. These totals count the same twelve experiments once each. Sizes of cohorts differ and the cases have no probability weights.

![Agreement at two spatial scales](../../../outputs/wingdam_surveys/Scales.png)

Across the [twelve cases](../../../outputs/wingdam_surveys/access/shifts.csv) the original 10 m grid gives a shared fraction of 61.5% in 08 and 57.7% in 18. Subdividing it into 5 m squares reduces these to 39.0% and 36.7%. Shifting the 5 m grid by half a cell along either or both axes gives ranges including the original of 37.4–39.1% and 34.0–36.7%. The percentages are sums of the minimum spatial shares. The number of orange squares counts any nonzero agreement, including a single survivor in one of the cases. The map cannot distinguish a productive spot within a zone.

The [grid sensitivity test](../../../outputs/wingdam_surveys/crossed/shifts.csv) gives 71.2% shared spatial distribution in 08 and 69.5% in 18 on the original 10 m grid. Across shifted 5 m grids those values fall to 51.5–53.3% and 47.6–49.5%. This comparison uses independent distributions, while the following map follows identical particle IDs across five flow histories.

![Same simulated particles tested under five histories](../../../outputs/wingdam_surveys/Histories.png)

## Evidence and how it was used

The original [data inventory and checksums](../sources.json) and [case study](../README.md) describe acquisition, processing, coordinate systems, boreholes and geophysical context. The target line is 2,881.26 m long, in NAD83(CSRS) UTM zone 10N, EPSG 3157. Distance increases downstream. Zones 08 and 18 span approximately 1,008–1,153 m and 2,449–2,593 m from the model inlet. They are fixed reporting intervals, not field polygons. Finer station values in the tables support reproducibility.

| Question | Evidence | Use in the calculation |
|---|---|---|
| Where are the banks? | [BC TRIM, 13 July 1996 source](banks/README.md) gives a median apparent high-water span of 20.65 m in Zone 08 and 13.50 m in Zone 18. The [12 readable aerial spans](rock/technical.md) have medians of 13.75 and 8.75 m over the downstream halves. | The maps and photos have no matching stage. We compare widths, offsets and simulated stop positions separately. No forced channel wall, fitted water level or historical discharge. The TRIM layer is access only. We provide derived section statistics, attribution and verification instructions. |
| How deep is the modern bed? | [Terrain and search record](terrain/README.md) and [water surveys](water/README.md) cover GeoBC, hydrographic and flood inventories, satellite passes, fisheries records, maps and sections. No verified submerged surface was found here. | We area-average the 1 m [GeoBC topographic LiDAR](https://catalogue.data.gov.bc.ca/dataset/d08b2795-d192-4377-8056-eccef50296e6) over 45,018 triangles. A ground return in a wet pixel need not be the bed. Do not use the predicted water depths as measured soundings. |
| Is there an alternative channel shape? | [1938 drawings G and I](https://propertyfile.gov.bc.ca/reports/PF014812.pdf#page=88), [independent plan](https://propertyfile.gov.bc.ca/reports/PF014838.pdf) and the [8 September 1995 Site 5 field card](https://a100.gov.bc.ca/pub/acat/documents/r7460/FishHabitatInventoryofSwiftRvrWatershed1995-CA964_1153506896825_373a51358c6047808e2bebf423781f28.pdf#page=19) upstream. The card gives 9 m wet width and average maximum depths of 0.30 m in riffles and 0.80 m in pools. | The [profile test](relief.py) normalizes and symmetrizes the historical shapes, blends widths with the card and tapers the adjustment near the banks. The assumed 0.30 m cap lowers 8,087 cell means by at most 0.293 m. This is an experiment. The card supplied the scale so it cannot validate the result. |
| Which gravel is local? | Six 2021 [ARIS 40787](https://apps.nrs.gov.bc.ca/pub/aris/Detail/40787) stream records rechecked against 173 rows. Bar 59503 lies in Zone 08. Bars 59506 and 59507 bracket Zone 18, about 166 m upstream and 52 m downstream. [Observations and coordinates](gravel/README.md). | Interpolate fractions to the 193 reach centres. A landing samples the host size under [the mixed gravel rule](../../../docs/BED_STORAGE.md#mixed-gravel-at-a-landing). These are descriptions of bars and a vegetation trap. The observations lack measured pore widths, sampling weights, permeability or a continuous sieve curve. |
| Can exposed rock trap the grains? | [ARIS 39999](https://apps.nrs.gov.bc.ca/pub/aris/Detail/39999) and 40787 contain 33 fracture and 11 joint orientations at 41 locations. The closest orientation is 655 m from 08 and 726 m from 18. [Structural audit](rock/README.md) includes 21 modern drill collars, logged intervals, exposure records and regional mapping. | No modern bed cell was assigned aperture, shelter or trapping probability from these measurements. A mapped thrust crosses the line roughly 4 m before Zone 18 at regional map scale. It warrants a field check. Rock orientations, clay-filled structures and rock at drill depth cannot establish an opening in flowing water. |
| What lies underneath? | [1959 seismic estimates](https://apps.nrs.gov.bc.ca/pub/aris/Report/00292.pdf/#page=8) suggest minimum cover of 45.1 and 62.5 m near Zone 08. A [2015 line](https://apps.nrs.gov.bc.ca/pub/aris/Report/36142.pdf/#page=65) intersects Zone 18 at approximately 2,586 m with a 35.62 m drawn difference between survey surface and interpreted deep rock. | These are nearby or directly crossing constraints on deep structure. The top line has uncertain datum and stage. Its relative profile is almost equally consistent with both model surfaces. Neither depth is a measure of water or loose gravel in the present creek. |

At 59503 the recorded proportions are 40% cobbles, 30% pebbles, 10% sand, 10% silt and clay and 10% organics. The two sites bracketing Zone 18 both give 40%, 20%, 20%, 10% and 10% in the same order. Their boulder descriptions differ. No recorded percentage was assigned to boulders. Screening and subsampling for [the geochemical programme, section 6.1.1](https://apps.nrs.gov.bc.ca/pub/aris/Report/40787.pdf/#page=35) cannot recover a grain-size distribution for the whole bed.

Site 5 adds a separate visual estimate of 30% below 2 mm, 20% at 2–64 mm and 50% at 64–256 mm. The preferred card location projects near station 295 m and influences the first 27 reaches. The alternate fisheries position projects near 660 m. We tested both. The 1938 shape calculation uses a historical borehole registration as a locator only. The viewer marks the separate five-workings fit, which differs by less than 1.5 m along the channel but up to about 20 m in plan. [Details of both fits](water/README.md) explain why neither drawing identifies the present underwater bed.

The [1933 Geological Survey account, pp. 51A–52A](https://publications.gc.ca/collections/collection_2017/rncan-nrcan/M41-2-1933-A-eng.pdf#page=54) describes a canyon and buried gravel workings. Its historical observations provide context without supplying a local fracture aperture or a modern particle shape factor. The earlier [subsurface work](../README.md) and [Eberle et al.](https://doi.org/10.1016/j.jappgeo.2016.10.023) motivate keeping geophysics, geological interpretation and active surface transport separate.

## How the replays work

[Water Survey of Canada station 08KE004](https://wateroffice.ec.gc.ca/report/data_availability_e.html?parameter_type=Flow&station=08KE004&type=historical) has 337 daily means over parts of three years. We used the highest available daily mean in each year as day 20 in a [35-day window](../../../outputs/wingdam_surveys/flow/aligned_gauge.csv). Only part of each year is observed. Even the smaller summer pulse is informative. No annual peak, return period or subdaily peak can be inferred. The [provincial Beaver Pass study](https://www2.gov.bc.ca/assets/gov/driving-and-transportation/transportation-infrastructure/contracting-with-the-province/documents/26201-0000/sch_t3_-_1_-_beaver_pass_-_hydrotechnical_design_report.pdf#page=11) also cautions against a local frequency analysis from this short record.

| Gauge window | Highest available daily mean | Date of high | Notes |
|---|---:|---|---|
| 4 May – 7 June 1938 | 22.5 m³/s | 23 May | First window in all five shared-start histories |
| 27 April – 31 May 1939 | 49.3 m³/s | 16 May | Includes six flagged estimates, preserved in all schedules |
| 24 June – 28 July 1940 | 10.4 m³/s | 13 July | Summer record, incomplete spring coverage |

All field measurements retain their own dates. Using historical flows on 2024 terrain is a controlled experiment. The model omits the gaps between windows and freezes all state during those gaps. The first rising day at or after each transition redraws local scour susceptibility. For calendar order those days are 36 and 72. The 105-day ordered run is one schedule, with a `window` column for each of the three blocks in [schedule.csv](../../../outputs/wingdam_surveys/sequence/chronological/linear/schedule.csv).

* [ANUGA](../hydro2d/README.md) solves two-dimensional shallow-water flow to near-steady conditions at each distinct discharge on each surface. We use the prior mesh topology, inlet, normal-stage outlet and assumed Manning roughness n = 0.045 s/m^(1/3). Local total boundary stress is a proxy for the stress on a grain. The proportion dissipated by form drag is unknown. Cells must be wet and hydraulically connected. The solver does not integrate an unsteady flood wave across the day boundaries. Local velocities, depths and shear are model estimates. [Widening the model corridor](boundary/README.md) was a separate boundary sensitivity test.
* [Replay settings](replay.yaml) and [particle configuration](../wingdam.yaml) give 1,000 parcels per diameter of 0.05, 0.1, 0.5, 1 and 3 mm, density 19,320 kg/m³ and assumed shape factor 0.8. The principal runs release at the inlet over 48 hours in proportion to water flux across the inlet. No later replenishment. A 0.0002 kg parcel carries representative mass. Its model diameter controls settling and movement. The source and size mix are uncalibrated.
* [Contact and scour equations](../../../docs/BED_STORAGE.md) use a log-uniform diameter inside each class, a single idealized gravel layer, full assumed access to geometrically available openings, separate random draws for contact texture and a 150 m stress window for disturbance. This is an intentionally permissive access scenario. Mineral fines block entry in a second treatment. In a third, the median used for scour includes those fines as well. The cases use the same bar observations, with different physical interpretations. Sediment supply, armouring, exposure, scour and refill need measurement.
* The [ordered tests](SEQUENCE.md) compare 1938 followed by 1939 and 1940, the last two reversed, two more 1939 windows, two more 1940 windows, or two more 1938 windows. All five share the first 35 days and particle IDs. The [intersection](../../../outputs/wingdam_surveys/sequence/intersection.csv) contains 970 of 1,404 in Zone 08 and 703 of 845 in Zone 18. These are outcomes of specified scenarios. The random sequence can diverge after the first window, so an order difference also includes stochastic disturbance.
* For a separate repeated-1939 comparison, each release starts in 1939 and plays that same window three times. Under continuous shear the updated run holds 50.50 and 43.25 parcels per release, ranking fourth and fifth. Using the historical profile test lowers these to 50.00 and 36.94, ranking fourth and ninth. No such rank is a prediction of grade. [All cases](../../../outputs/wingdam_surveys/tables/focus.csv) include width, resolution, temperature, access, source, host material, sampling and alternate forcing checks.
* [Two current-meter readings](gauging/README.md) on 16 June 1987 give 3.95 m³/s at 9.5 °C and 4.70 m³/s at 11.0 °C. A [separate experiment](../../../outputs/wingdam_surveys/Release.png) holds one pair constant for the initial 48 hours and then plays all three 1939 windows, a total of 107 simulated days. Its control uses the first two 1939 flows before the same three windows. Neither reading was turned into an inflow correction. [Water properties](temperature/README.md) document the additional temperature tests and their limitations.

## Reading the outputs

Use the [standalone explorer](../../../outputs/wingdam_surveys/Survey.html) after extracting the download. It requires a current browser. Select the three-year run and continuous shear to switch both the channel surface and the role of fines. Grain paths are a separate animation of recorded travel segments in the 1939 experiment. Pauses in motion are skipped there. On the residence map dots mark initial stops, including grains that later restarted.

* The [five histories](../../../outputs/wingdam_surveys/sequence/identity.csv.gz) use the same starting positions. Join by seed and parcel ID. The [six-bed maps](../../../outputs/wingdam_surveys/crossed/cells.csv) compare different groups. Each square records the number held in each case across the 16 runs. Within each zone, divide each case by its own total to get its spatial shares. Sum the **minimum share across all six** in each square to measure common location. The minimum is a sensitivity statistic, with no guarantee of a deposit. [Grid checks](../../../outputs/wingdam_surveys/crossed/shifts.csv) include 5, 10 and 20 m squares and four grid origins per scale.
* [Bank comparison](../../../outputs/wingdam_surveys/Banks.png) and [all simulated sections](../../../outputs/wingdam_surveys/observations/bank_sections.csv) separate the continuous span through the model axis from the sum of all connected wet intervals. Overlap equals their common length with the 1996 span divided by union length. The [position check](bank_residence.py) linearly interpolates rounded widths and signed midpoint offsets at the stations nearest the grains, holding end values constant. The [shift tests](../../../outputs/wingdam_surveys/observations/bank_residence.csv) move the simulated cloud 5 m or 10 m in eight compass directions. They illustrate registration sensitivity. They give no confidence limits on field positions.
* Compare [the two channel shapes](../../../outputs/wingdam_surveys/Survey.html#sections) at the highest available daily flow of 49.3 m³/s. In Zone 18 the median continuous wet width through the axis changes from **59.80 m** on the LiDAR surface to **38.26 m** on the profile test. The median of the maximum depths across the 12 sections rises from 1.25 to 1.44 m. Zone 08 changes from 44.09 to 42.08 m wide and 1.08 to 1.23 m deep. These [modelled values](../../../outputs/wingdam_surveys/observations/bank_flows.csv) allow overbank flow and disconnected pieces of a transect. The change in Zone 18 illustrates how a small bed adjustment can change simulated floodplain connectivity. The 1996 bank lines have no associated discharge to decide which result is closer.
* [Survey.kmz](../../../outputs/wingdam_surveys/Survey.kmz) opens in Google Earth or another KML reader. Select a zone for the ordered means, a square for agreement across the twelve cases with some pore access, or a field marker for its source. The model transect folder is hidden initially. Amber and rust squares held particles in all twelve tests. Rust marks cells with at least 2% of the zone’s final residents in each test. Grey indicates a hold in only some tests. The colours describe model agreement. No raw bank lines or third-party base imagery are embedded.
* [Survey.gpkg](../../../outputs/wingdam_surveys/Survey.gpkg) has a [layer inventory](../../../outputs/wingdam_surveys/layers.csv). In `simulated_sections`, discharge in attribute names is L/s and depths are metres. The lines are model sampling transects. The `simulated_five_histories` layer includes every qualifying stop from the calendar test in both zones. Select `in_all_five` for the shared IDs. The `simulated_six_beds` layer gives 10 m cells for the original six cases. The `simulated_twelve_beds_10m` and `simulated_twelve_beds_5m` layers combine those cases with the six additional tests allowing partial pore entry. Each treatment field without a percentage suffix counts pooled survivors at day 105. See the matching [twelve-case cell table](../../../outputs/wingdam_surveys/access/cells.csv). [Residence.tif](../../../outputs/wingdam_surveys/Residence.tif) uses disjoint 10 m pixels for four **single-year** tests and two routing methods. Its [32 bands](../../../outputs/wingdam_surveys/bands.csv) store mean counts per release, with nodata where no day-2 grain qualified.
* [Hydraulic area](AREA.md), [temporary stops at triangle edges](FACE_CHECK.md) and [analytical cover check](SEQUENCE.md) test different failure modes. All three crests can move an exposed grain at each final target position in the reference calendar run. Cover protects those grains. The 1940 window produces no more losses in either zone in that run. The gravel threshold prevents any 1940 scour at all 760 surviving Zone 18 positions. The [matched-cover test](../../../outputs/wingdam_surveys/Cover.png) isolates later scour at exactly the same starting positions. With fines included, every occupied reach meets the model’s 1939 scour cap. The lowest modeled retention outcomes are especially uncertain.
* Time series, schedules, cell fields, size bins, counts, mass budgets and release-level results are in the full distribution. Reference paths retain one seed per detailed case. The ensembles store sufficient summaries for verifying every release, with individual day-2 records for the mapped cases. The [verification record](../../../VALIDATION.md) lists the numerical tests. Metal grade, resource potential and commercial viability cannot be inferred.

## Reproduce

Use Python 3.12, a fresh virtual environment and an extracted copy of the **full** archive. The small views download has no simulation environment. From the repository root, the first command after installation performs the calendar test for one seed without ANUGA or network access.

```bash
python -m pip install -e .
python studies/wingdam/survey_update/sequence.py --single outputs/my_three_years
python studies/wingdam/survey_update/sequence.py --cross profile_mobile --single outputs/my_profile
python studies/wingdam/survey_update/sequence.py --access-pct 25 --single outputs/my_access
goldflow cycles --config studies/wingdam/survey_update/replay.yaml \
  --cells outputs/wingdam_surveys/flow/cells.npz --linear-stress --output outputs/my_1939
```

The three `--single` commands require new or empty output directories. The first should give day-105 counts of 71 and 44 for seed 42026 on the tested build. The second changes both bed shape and gravel treatment. It should give day-105 counts of 27 and 16. The third uses 25% access and should give 25 and 30. The final command repeats 1939. Inspect `zones.csv` in the single-run outputs for the day-2 and day-105 counts. These are single realizations, so compare them to the corresponding single-seed records.

### Check archived results

Install the extras needed for the checks you intend to run. The [constraint file](../../../docs/tested-constraints.txt) gives tested versions. The optional browser checks and video renderer use a local installation of Google Chrome. The commands in the rest of this guide run from `studies/wingdam` after the directory change. Run with Python assertions enabled.

```bash
python -m pip install -e '.[test,gis,report,survey,movie]' -c docs/tested-constraints.txt
python -m pytest -q
cd studies/wingdam
python scripts/sources.py --derived
python flood_evidence/check.py
python survey_update/banks/check.py
python survey_update/water/seismic_relief.py
python survey_update/verify.py
python survey_update/sequence_check.py
python survey_update/sequence_physics.py
python survey_update/crossed.py
python survey_update/access.py
python survey_update/check_arrival.py
python survey_update/face_check.py --all
python survey_update/overlap.py
python survey_update/check_viewer.py
```

The check scripts can replace derived tables of the same names. To preserve the delivered checksums run them on a separate copy. The site modules include the matched observation tables needed for offline replay. The original 2 GB study cache is omitted apart from the gauge records. The individual evidence notes give source URLs, verification steps and access conditions for additional downloads.

### Recompute the ensemble from the saved hydraulic fields

The following commands replace study products. Use an extracted working copy. The first group runs the release ensembles and takes longer than checking the archive. The last group produces the GIS package, static figures, report, standalone viewer and movie. Use the supplied figures if Chrome is unavailable.

```bash
python survey_update/paired.py all
python survey_update/results.py
python survey_update/verify.py
python survey_update/stability.py
python survey_update/sequence.py
python survey_update/sequence_check.py
python survey_update/sequence_physics.py
python survey_update/sequence.py --cross all
python survey_update/crossed.py
for level in 0 25 50 75; do
  python survey_update/sequence.py --access-pct "$level"
  python survey_update/sequence.py --access-pct "$level" --cross profile_combined
done
python survey_update/access.py
python survey_update/bank_residence.py
python survey_update/arrival.py simulate
python survey_update/arrival.py summary
python survey_update/check_arrival.py

python survey_update/contacts.py
python survey_update/local_fields.py
python survey_update/interpolated_area.py
python survey_update/measurements.py
python survey_update/section_view.py
python survey_update/geodata.py
python survey_update/earth.py
python survey_update/overlap.py
python survey_update/face_check.py --all
python survey_update/report.py
python survey_update/viewer.py
python survey_update/check_viewer.py
python survey_update/movie.py
```

The study uses seeds 42026–42041. For a smaller controlled rerun use `python survey_update/paired.py combined --methods linear`. The ordered simulation checks the first 35 days against the 1938 ensemble before comparing later windows. SHA-256 input digests tie each run to its water solutions and source data. Rebuild dependent particle products whenever a mesh or field table changes.

### Optional ANUGA rebuild

These commands regenerate the new water fields, reusing the verified [earlier mesh and boundary setup](../CYCLES.md#reproduce-the-study). Install the hydro2d extra first. The prior outputs remain inputs to comparative cases. If changing upstream inputs, use a fresh copy without the study’s temporary solver cache. `--parts N --part k` partitions the main and aligned flow solves over non-overlapping workers, for k from 0 through N−1. Complete all parts before export.

```bash
python -m pip install -e '../../[hydro2d]' -c ../../docs/tested-constraints.txt
python survey_update/water_fields.py prepare
python survey_update/relief.py
python survey_update/water_fields.py solve --threads 2
python survey_update/water_fields.py export
python survey_update/water_fields.py solve --year 1938 --threads 2
python survey_update/water_fields.py export --year 1938
python survey_update/water_fields.py solve --relief --threads 2
python survey_update/water_fields.py export --relief
python survey_update/seasons.py solve
python survey_update/seasons.py export
python survey_update/seasons.py solve --relief
python survey_update/seasons.py export --relief
python survey_update/visit.py temperatures
python survey_update/visit.py solve
python survey_update/visit.py export
python survey_update/lowflow.py solve
python survey_update/lowflow.py extend
python survey_update/lowflow.py export
for k in old section crest check; do python survey_update/timestep.py "$k"; done
data=../../outputs/wingdam_surveys/flow
for bed in area relief; do
  cells=cells.npz
  if [ "$bed" = relief ]; then cells=relief_cells.npz; fi
  python survey_update/rock/screen.py --cells "$data/$cells" --output "$data/$bed/structure"
  python hydro2d/wet_widths.py --input "$data/$cells" --output "$data/$bed"
done
```

To reproduce the inputs themselves, follow the [gravel](gravel/README.md), [rock](rock/README.md), [gauging](gauging/README.md), [water](water/README.md), [bank](banks/README.md), [terrain](terrain/README.md) and [temperature](temperature/README.md) notes. Run `python survey_update/omissions.py` after rebuilding the gravel profiles. No private survey, proprietary geological model, inferred assay or synthetic replacement was used for the real-data calculations.

## Highest-value field observations

1. Survey bed elevations and water levels along the [24 section lines](../../../outputs/wingdam_surveys/Survey.gpkg) together with discharge and a documented vertical datum. Repeat after high flow to distinguish scour from stage changes. The banks near the downstream end of Zone 08 deserve a registration check.
2. In both zones, collect separate bar, active-bed and subsurface size distributions including fines, boulder counts, packing and cover. Prioritize a direct observation inside Zone 18, where the current interpretation interpolates between bars.
3. If rock is exposed, record georeferenced polygons, open aperture, free depth, sediment mantle, filling, orientation and photographs with scale. Only translate measured openings into [slot inputs](../../../docs/BED_STORAGE.md#using-a-survey-in-two-dimensions). Check recovery and transport against independently collected tracer observations before any grade-related interpretation.
