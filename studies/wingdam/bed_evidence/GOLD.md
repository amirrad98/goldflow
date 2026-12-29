# Gold grain evidence for Lightning Creek

**The field records support testing a range of sizes. They do not determine the inlet mixture.** At six sites within the modelled corridor, field crews recorded visible gold in test pans in 2021. Five sites reported 38 colours in total. The first site only described very fine gold. The observations provide neither numerical grain diameters nor a measurement of gold passing a cross-section. The simulation applies historical daily discharges to modern terrain. These samples cannot validate retention during the 1939 hydrograph or its hypothetical repeats.

## Direct observations in the corridor

Van Breugel and Kocsis, [ARIS 40787](https://apps.nrs.gov.bc.ca/pub/aris/Detail/40787), [§6.1.1, printed pp. 24–25, PDF pp. 35–36](https://apps.nrs.gov.bc.ca/pub/aris/Report/40787.pdf/#page=35), describe one or two test pans per site followed by collection of a **separate** sediment sample through a 3 mm sieve. The sieve does not define a size threshold for the pan observations. The report describes 173 stream sites across the property. The six selected here are the same sites as in [channel_samples.csv](channel_samples.csv). See the [coordinate and selection audit](README.md) for locations, offsets and an alternative coordinate interpretation that excludes 59506.

| Sample | Downstream m | Setting | Total colours | Fine | Medium | Coarse |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| 48298 | 400 | Bar | — | — | — | — |
| 59503 | 1,125 | Bar | 8 | 4 | 2 | 2 |
| 59504 | 1,484 | Bar | 7 | 5 | 2 | — |
| 59505 | 2,064 | Vegetation trap | 15 | 5 | 5 | 5 |
| 59506 | 2,283 | Bar | 3 | 2 | 1 | — |
| 59507 | 2,645 | Bar | 5 | 4 | 1 | — |

Dashes preserve empty cells. The five numerical totals equal their respective sums of populated classes. Five of the seven recorded coarse colours come from one vegetation trap. All six sites carry a possible contamination flag. Unknown pan volume, operator recovery, site selection and previous sediment reworking prevent a transport-rate or downstream sorting estimate. No numeric class boundaries were found in the method or worksheet. A colour count is not a gold mass. Even for equal-density spheres, doubling diameter multiplies grain mass by eight.

**Provenance.** [gold_size.csv](gold_size.csv) extracts observations from the [ARIS digital attachment](https://apps.nrs.gov.bc.ca/pub/aris/Report/40787Z.zip/), member `Spreadsheets/Stream Samples Assay Complete 2021.xlsx`, sheet `survey_0`. See [source manifest](../sources.json) for archive SHA-256. The workbook SHA-256 is `0ac539505afdc61e6821e25a0e5804b4e16ad6301509e8267ff34ad1d70f13a2`. For reproduction, join rows 54 and 99–103 by column C to the channel sample IDs. Preserve AL (field visibility), P (contamination) and AG–AJ (total and three visual classes) verbatim, including blanks. AC54 provides the qualitative observation. ER and EW–EX (laboratory count and maximum dimensions) are empty for all six. V–Y describe the site sediment shape without identifying individual gold grains. The CSV contains no assay values. ARIS hosts author submissions. Consult the source terms before redistribution.

## Nearby evidence with different sampling conditions

* **Wingdam Creek, a separate stream.** J. M. Morganti (1984), [ARIS 12950, §§6–8, PDF pp. 8–9, Table 2](https://apps.nrs.gov.bc.ca/pub/aris/Report/12950.pdf/#page=8), examined June field samples after screening through 20 mesh, density separation and magnetic fractionation. Microscopy identified flat gold in the −35+60 and −60+150 mesh fractions. The table includes a tentative grain identification. Screen selection excludes large particles by design. Neither the mesh classes nor the shape descriptions establish Lightning Creek inlet fractions, equivalent sphere diameters or distances travelled.
* **Buried Deep Lead channel.** [Downie (2016), ARIS 36142, printed pp. 31–32, PDF pp. 38–39](https://apps.nrs.gov.bc.ca/pub/aris/Report/36142.pdf/#page=38), contrasts fine gold in 2015 drill returns with predominantly coarse flakes and nuggets in the 2012 bulk recovery. The author explicitly questions recovery of coarse grains by drilling. Material sampled around 49–50 m below surface is a different sediment archive. It supplies no surface release weights or modern crevice capture probabilities.

## Independent field analogue

[Day and Fletcher (1989), abstract, p. 1](https://doi.org/10.1016/0375-6742(89)90040-X), sampled 5 km of Harris Creek, British Columbia. Gold concentrations depended on bar setting and sampled fraction. The 74–105 μm heavy-mineral fraction of sandy gravel gave a more consistent signal than bar-tail pool sands. This supports testing how gravel retention and sampling position alter observations. It gives no site-specific penetration probability or depth for Lightning Creek.

## Natural gold laboratory analogue

Walsh and Rao (1988), University of Alaska Fairbanks, MIRL 76, [printed pp. 15 and 17, PDF pp. 24 and 26](https://dggs.alaska.gov/webpubs/mirl/report_no/text/mirl_n76.pdf#page=24) and [Tables 6–7, printed p. 27, PDF p. 36](https://dggs.alaska.gov/webpubs/mirl/report_no/text/mirl_n76.pdf#page=36), timed 30 selected natural placer grains per group in clear, still water. They screened for regular shapes. Their nominal dimension is the geometric mean of two projected axes, √(ab). Corey shape factor is thickness c divided by √(ab). Below, the measured speeds and reported 95% confidence half-widths for group means have been divided by 100 to convert cm/s to m/s.

| Nominal size (mm) | Corey factor | Mean mass (mg) | Mean fall speed (m/s) |
| ---: | ---: | ---: | ---: |
| 0.297 | 0.3 | 0.078 | 0.089 ± 0.004 |
| 0.297 | 0.7 | 0.231 | 0.179 ± 0.006 |
| 1.41 | 0.1 | 3.1 | 0.184 ± 0.009 |
| 1.41 | 0.7 | 15.1 | 0.468 ± 0.027 |

The flatter groups settled more slowly. Their masses also differed. These are laboratory comparisons outside the study area. GoldFlow's `shape_factor` multiplies fall speed and cannot be equated with a Corey measurement. It leaves critical shear and the pore geometry unchanged.

## How to use the evidence

1. Keep the reference mass allocation explicitly hypothetical. Report persistence by simulated diameter. For a new assumed mass fraction wᵢ per class, let Nᵢ be released parcels, Aᵢ the resting reference group and Pᵢ the continuously resident subset at the chosen date. With independent parcels of equal weight within each class, the share of supplied mass that persisted is Σ wᵢPᵢ/Nᵢ. Conditional survival is that sum divided by Σ wᵢAᵢ/Nᵢ when the denominator is positive. Comparing pure classes, the equal-mass mixture and a mixture omitting 3 mm isolates sensitivity to the coarse class without fitting the pan data.
2. Compare the measured settling speeds against the reference law at each diameter using the experiment below. Neither these tests nor the pan observations constrain the threshold for a resting flake or the probability of entering gravel.
3. For a field calibration, record replicated size-resolved **mass flux** at the inlet during rising and falling stages, including the sampled duration, sediment fraction, recovery by size and blanks. Measure individual grain axes, mass, composition and fall speeds. For burial, pair before/after bed samples at known depths with scour measurements and independent tracer recovery.

## Reproducing the fall-speed comparison

Run `python studies/wingdam/bed_evidence/settling.py` from the repository root after preparing the [reference flow table](../hydro2d/fields.csv). The script requires all 29 hydraulic solutions. It writes [settling.csv](../../../outputs/wingdam_cycles/settling.csv), one row per size, fall-speed assumption and seed. Each of six settings uses the same 16 seeds, 42026–42041. Event histories can diverge once transport differs.

Each simulation releases 1,000 parcels of a single size during days 1–2. At 0.0002 kg per parcel the hypothetical release is 0.2 kg per experiment. The lab grain masses have no effect on that weighting. The [cycle settings](../cycles.yaml) preserve the same bed assumptions and three consecutive 35-day blocks. Only block one uses the historical sequence in its original time window. Blocks two and three repeat it without new material.

The reference law uses the study fall-speed multiplier of 0.8. Each analogue run substitutes just one measured mean using `settling_m_s`. The laboratory Corey factor labels the group and never enters the equations. Projected √(ab) substitutes for the model's single diameter in the entrainment and pore equations. A flake's volume-equivalent diameter and thickness may differ greatly from this width. Density stays at 19,320 kg/m³ and the critical stresses remain 1.595 and 11.887 Pa for 0.297 and 1.41 mm respectively. Changing fall speed affects the Rouse number, motion regime, downstream speed in suspension and probability of bed contact. It cannot simulate flake orientation, pivoting or grain passage edge-on.

`eligible_d2_n` counts parcels resting after travel at the end of day 2. `persistent_d*_n` counts those that never restarted through the indicated day. `rest_d*_n` includes later arrivals and newly settled parcels after travel. `exited_d*_n` is cumulative. `suspended_length_time_fraction` measures the share of reach length × days in block one where motion is possible and classified as suspension, irrespective of whether any parcels were present.

## Simulation results

**At 0.297 mm, the two laboratory speeds gave 130 and 225 continuously resident parcels per 1,000 released after all three blocks.** Most of the difference was already apparent in how many parcels had stopped by day 2. At 1.41 mm, changing the speed produced a smaller difference in final continuous residence, even though the model frequently switched between bedload and suspension across the two experiments.

Counts are averages across 16 seeds. The last column divides the sum of day-105 persistent counts by the sum of eligible counts across those seeds. Read day 35 as the end of the historical forcing window and day 105 as the end of the second hypothetical repeat.

| Size (mm) | Speed (m/s) | Basis | Eligible day 2 | Persistent day 35 | Persistent day 105 | Exited day 105 | Day 105 / eligible |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 0.297 | 0.089 | Laboratory | 218.3 | 177.0 | 129.7 | 865.1 | 59.4% |
| 0.297 | 0.164 | Reference | 380.8 | 305.2 | 215.4 | 766.1 | 56.6% |
| 0.297 | 0.179 | Laboratory | 408.1 | 326.6 | 224.8 | 754.3 | 55.1% |
| 1.410 | 0.184 | Laboratory | 691.9 | 533.6 | 354.4 | 566.8 | 51.2% |
| 1.410 | 0.452 | Reference | 746.6 | 568.8 | 365.1 | 498.9 | 48.9% |
| 1.410 | 0.468 | Laboratory | 746.6 | 568.8 | 365.7 | 498.4 | 49.0% |

For the smaller grains, the slower fall speed reduced bed contact in the model. Fewer parcels became eligible, yet a larger share of that smaller group persisted. The day-2 groups include different grains and locations. Their conditional percentages cannot isolate the effect of fall speed on survival at a fixed site. The 1.41 mm laboratory cases had overlapping day-105 ranges across seeds (341–390 and 332–392). Seed ranges measure simulation variability at fixed settings. They omit uncertainty in the empirical equations, channel geometry and actual gold supply.

All 96 runs passed the daily mass and event checks. The largest absolute discrepancy was 1.39 × 10⁻¹⁶ kg. The SHA-256 of the 29-discharge hydraulic table used here was `8bf8871d2a710a500b95c17afa684f1e68262d2035b07406f3021f5a5096f7ac`.
