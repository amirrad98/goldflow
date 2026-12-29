# Sensitivity to six estimated daily flows

[Study](../CYCLES.md) · [Gauge record](README.md) · [Input days](../../../outputs/wingdam_cycles/gauge_forcing.csv) · [Seed results](../../../outputs/wingdam_cycles/gauge_trials.csv) · [Totals](../../../outputs/wingdam_cycles/gauge_totals.csv) · [All zones](../../../outputs/wingdam_cycles/gauge_zones.csv)

**The estimates had little effect on the main zone comparison in these two tests.** Zone 08 ranked first by continuous resident count in the reach calculation and second in direct 2D tracking after 105 days under every schedule. Zone 05 ranked 17th and first, respectively. The disagreement about Zone 05 persists even after changing all estimated days. Its [sensitivity to triangle boundaries](../hydro2d/FACES.md) warrants separate attention.

## What changed?

The published [Water Survey of Canada record for 08KE004](https://api.weather.gc.ca/collections/hydrometric-daily-mean/items?STATION_NUMBER=08KE004&limit=1000&f=json) flags six estimates during the 35 days from 27 April through 31 May 1939. The main study uses all six published values. We tested two **counterfactual** schedules. One held the last unflagged daily mean before each gap. The other used the first unflagged daily mean after it. Both preserve all unflagged days, including the three crest values. The alternatives are simple sensitivity tests. The true daily flows could have fallen outside either choice.

| Estimated date, 1939 | Published (m³/s) | Preceding unflagged day | Following unflagged day |
|---|---:|---:|---:|
| 30 Apr | 20.9 | 21.3 on 29 Apr | 19.8 on 3 May |
| 1 May | 20.6 | 21.3 on 29 Apr | 19.8 on 3 May |
| 2 May | 20.2 | 21.3 on 29 Apr | 19.8 on 3 May |
| 5 May | 14.2 | 14.0 on 4 May | 14.4 on 6 May |
| 10 May | 12.9 | 12.9 on 9 May | 12.9 on 11 May |
| 27 May | 19.4 | 20.4 on 26 May | 18.3 on 28 May |

Only five numbers change because 10 May and both its neighbouring dates have the same discharge. The published daily means sum to 61.628 million m³ of water over 35 days, treating each day as 86,400 s. The preceding-day schedule gives 61.887 million m³ (+0.42%) and the following-day schedule 61.352 million m³ (−0.45%). All three use exact discharges from the prepared [water library](../hydro2d/README.md). The published sequence uses 29 distinct solutions. Each test uses 24.

## How we measured persistence

Each schedule runs for 35 days, followed by two hypothetical repeats of itself. No particles enter after day 2. The trials use 5,000 equal-weight parcels, the reference open-gravel assumption, the same rules for scour and re-exposure, and the main grid. The reach method uses 193 forward-weighted averages. The direct method tracks trajectories on 45,018 triangles using cell-constant stress. The 16 common seeds are 42026–42041. The 96 runs comprise 32 checks of the published baseline and 64 additional simulations.

Results count previously moving parcels at rest on day 2 that never restarted through the specified day. Late arrivals and redeposition after pickup are excluded. Each count is a 16-seed mean. Ranks use mean counts across 20 zones within a routing method and schedule. Survival in the CSVs divides total continuously resting IDs by total eligible IDs across those seeds. In the files, `anuga` denotes the reach calculation and `paths` the direct calculation. Both use ANUGA water solutions.

## What persisted?

| Routing | Daily flow schedule | All zones, day 35 | All zones, day 105 | Zone 08, day 105 | Zone 05, day 105 | Zone 18, day 105 |
|---|---|---:|---:|---:|---:|---:|
| Reach means | Published | 1,228.13 | 759.31 | 74.38 | 16.06 | 55.81 |
| Reach means | Preceding | 1,228.13 | 759.31 | 74.38 | 16.06 | 55.81 |
| Reach means | Following | 1,228.13 | 759.31 | 74.38 | 16.06 | 55.81 |
| Direct 2D | Published | 1,046.75 | 671.38 | 56.06 | 126.25 | 41.06 |
| Direct 2D | Preceding | 1,046.75 | 670.06 | 55.69 | 126.38 | 41.13 |
| Direct 2D | Following | 1,046.75 | 669.50 | 55.44 | 126.38 | 41.00 |

At day 35, counts matched the published run for every seed and zone within each routing method. Through day 105 this also held for reach means. Direct counts through day 105 differed for one seed with the preceding values (42031, down 21 parcels across all zones). The following values changed that seed by the same amount and one other (42029, down 9). Only Zones 02 and 12 swapped ranks, 12th and 13th, in the following-value direct test. These checks compare counts. Matching counts do not demonstrate identical motion.

The three crest values were unchanged by design and the total water volume changed by less than half a percent. This narrow test gives little information on how unobserved instantaneous peaks or a different flood season would change the result. The largest absolute daily mass residual in the 96 simulations was 1.33 × 10⁻¹⁵ kg for a normalized 1 kg release.

## Reproduce and verify

Run from `studies/wingdam` in the installed GoldFlow environment after the two reference ensembles have been generated.

```bash
export OMP_NUM_THREADS=1
python scripts/gauge_controls.py
python scripts/gauge_controls.py --check
```

The [script](../scripts/gauge_controls.py) checks the prepared series against [the archived agency data](../raw/08KE004.geojson) and records both substitute source dates. During simulation it checks the daily water sequence and original flags, release schedules, parcel sizes, mass closure and agreement of zone totals with the daily ledger. It compares the ID-ordered release times, diameters, masses, and the first three daily snapshots across all schedules within each method and seed. The fingerprint covers state, reach, reach offset, distance travelled, cover and pickup counts, plus cells and projected positions for direct paths. These snapshots include the day-2 population and end before the first estimated day.

The offline `--check` reads the four archived CSVs without running transport. It checks the source, substitutions, complete seed and zone coverage, paired initial fingerprints, nonincreasing residence, reported mass residuals and summary calculations. Published counts must match every seed and zone in both original ensembles. Seed 42026 is also checked against the archived particle trajectories. Common seeds align initial conditions. Different subsequent motion can change the sequence of random draws. Small differences in mean counts can reflect stochastic variability. No field observation here tests a gold concentration or confirms an accessible bedrock trap.
