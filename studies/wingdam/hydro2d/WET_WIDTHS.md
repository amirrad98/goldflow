# How closely does the modeled water follow the mapped channel?

**At the first crest, the median intersection of modeled and mapped intervals was 58% of their union. At the upstream boundary of reach 41 it was just 20%.** The local mismatch matters when interpreting a simulated slowdown there. No contemporaneous waterline or discharge measurement identifies which footprint best represents that bend.

This is a spatial consistency check. The 1939 daily means drive 29 steady model solutions over June 2024 terrain. Neither the mapped river nor the 2021 sample locations provide a measured wet outline at these flows. No parameter was adjusted using the comparison.

## Results

The table highlights four measured flows. The [BC Freshwater Atlas polygons](../derived/fwarivers.json) intersect the central part of 182 of 560 interior transects. The atlas median across those 182 is **25.47 m**. Absence of a central polygon interval on the other 378 transects is treated as missing comparison data. The median LiDAR span at the +0.35 m terrain threshold across all interior sections is 18.00 m. That threshold describes relief and has no known corresponding discharge.

| 1939 date | Daily mean (m³/s) | Median wet span, all 560 (m) | Median wet span, paired 182 (m) | Median absolute difference from atlas (m) | Median intersection / union | Median excluding clipped pairs |
|---|---:|---:|---:|---:|---:|---:|
| 27 Apr | 7.99 | 18.96 | 19.13 | 7.43 | 50.2% | 50.6% (178 pairs) |
| 29 Apr | 21.30 | 21.84 | 22.04 | 5.97 | 58.1% | 59.3% (178 pairs) |
| 16 May | 49.30 | 29.53 | 29.36 | 6.44 | 58.2% | 58.2% (158 pairs) |
| 25 May | 22.40 | 22.10 | 22.05 | 5.90 | 58.1% | 59.3% (178 pairs) |

At 49.30 m³/s, 50 of 560 modeled intervals reach at least one end of a 90 m transect. Those widths are lower bounds. The other flows have no clipped modeled intervals. Four mapped intervals are clipped. The last column excludes either type and therefore compares a different set at peak flow. These figures are unweighted medians of individual transects. Nearby sections are spatially correlated.

**Coverage by zone.** The 182 paired sections all fall in nine zones (01–05 and 11–14). At 21.30 m³/s Zone 05 has just five pairs among 29 sections, with median overlap 34.6%. Three of those mapped intervals reach a section end. Neither Zone 08 nor Zone 18 has a mapped centre interval at any of its 29 interior sections. The model gives median widths of 22.28 and 22.64 m at that discharge. These are estimates without local Atlas comparisons. Site 59503 is a bar sample in Zone 08 and supplies no matched water level.

**Reach 41, station 612.23 m.** The 21.30 m³/s solution covers 22.76 m across the transect. The atlas interval is 35.43 m wide, with only 9.73 m common to both. Two more transects assigned to the reach have no central atlas interval. The 49.30 m³/s simulated span reaches the transect limit and covers at least 62.31 m here. A field survey should measure the lateral position and distribution of flow as well as its width before interpreting this location.

All six [2021 sample positions](../bed_evidence/channel_samples.csv) fall within all 29 simulated footprints when using their projected East and North columns. The sites were selected for lying within a channel-width buffer, with five on bars and one at a vegetation trap. This selection favours agreement. Alternate coordinates move one point outside the original buffer. No evidence proves any point was submerged on its sample date.

## Calculation and reproduction

Run `python studies/wingdam/hydro2d/wet_widths.py` from the repository root. The script reads the [main-grid archive](../../../outputs/wingdam_cycles/flow/cells.npz) without running ANUGA. It exports [16,820 section–flow pairs](../../../outputs/wingdam_cycles/flow/widths_sections.csv), [29 summaries](../../../outputs/wingdam_cycles/flow/widths_summary.csv) and [580 zone–flow summaries](../../../outputs/wingdam_cycles/flow/widths_zones.csv).

1. Match the exported states to every distinct 1939 daily mean. The mask calculated by [Corridor.connected](coupling.py) retains triangles deeper than 0.02 m with a wet edge path to the inlet. Exclude the artificial inlet and outlet extensions by centroid station. Check the area of each union of triangles against the sum of the cells.
2. Rebuild the 580 [original transects](../derived/cross_sections.csv) from their projected centres and the smoothed normals in [channel.py](../scripts/channel.py). Each extends 45 m either side. Preserve the original curved-line distance `s_m`, and calculate `station_m` by projecting onto the 2,881.26 m reach polyline. Every third station coincides with a reach vertex. Assign joins to the downstream reach. Exclude the first and last 45 m from summaries to reduce terminal clipping.
3. For each polygon layer and section, retain the longest intersection passing within 0.1 m of its centre. This omits separate intervals, even if connected elsewhere. Recomputed atlas widths must agree with the stored values within 0.000001 m, a software tolerance only. The comparison uses mapped intervals and simulated intervals on the same signed axis. `overlap_fraction` divides the common interval length by the union length. It is a one-dimensional measure, not a percentage of the floodplain.
4. The [Freshwater Atlas river polygons](https://catalogue.data.gov.bc.ca/dataset/f7dac054-efbf-402f-ab62-6fc4b32a619e) provide a separate mapped outline. The related atlas stream line helped constrain the original route. The LiDAR terrain, centreline and normals are shared with the simulation. Neither constitutes independent hydraulic validation. Decisive evidence would include surveyed wetted edges, stage, bed sections and velocities paired with local discharge on the same date.
