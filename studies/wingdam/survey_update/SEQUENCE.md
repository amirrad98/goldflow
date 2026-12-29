# Why did both zones retain every remaining parcel in the last window?

The **1940 window was too weak to disturb much of the modelled gravel**. At every Zone 18 position that lasted through day 105, the largest gravel Shields parameter in that window was at most 0.02715. The [storage law](../../../src/goldflow/particles/storage.py) sets scour to zero up to 0.031. That rule prevented any scour at 760 of 760 final positions in Zone 18 and 938 of 1,130 in Zone 08. A different gravel size or scour threshold could change this result.

The calendar-order run uses continuous shear within triangles, the 2024 terrain and three 35-day gauge windows. The peaks were 22.5, 49.3 and 10.4 m³/s in 1938, 1939 and 1940. The model skips the gaps with all particle and bed states frozen. It adds no new supply after day 2.

| Zone | Stopped after motion on day 2 | Still there day 35 | Day 70 | Day 105 | Held in all five histories |
|---|---:|---:|---:|---:|---:|
| 08 | 1,404 | 1,284 | 1,130 | 1,130 | 970 |
| 18 | 845 | 806 | 760 | 760 | 703 |

Counts pool 16 releases of 5,000 equal-weight parcels. The first restart ends residence, including a move followed by a return. The last column matches seed and parcel ID across five alternative histories with a common first window. The later windows use 1939 then 1940, the reverse order, or two copies of any one of the three years. Random scour draws can diverge between histories. The intersection describes this set of simulations.

## Flow and cover

All final positions were connected to flowing water at each crest. At the weakest crest, the smallest ratios of local shear to the threshold for an **exposed** grain were 2.05 in Zone 08 and 3.08 in Zone 18. The model protects a grain while cover is positive. Low flows in the 1940 window temporarily left 25 and 19 final positions, respectively, outside the model's connected wet cells. This check distinguishes gravel protection from a stalled flow field.

## Independent count check

Each of the 2,090 day-35 survivors had positive cover `D` at zero scour. On days 36 and 72 the model draws a fresh unit exponential value `R` for each resting grain. Day 71 has zero scour here. At these positions the largest scour scale `S` in each window occurs at the crest. If `R × S ≥ D`, the grain is exposed at peak flow. The integrated restart hazard for an exposed grain over that day exceeds 50, so its probability of avoiding restart is below `exp(−50)`.

The conditional probability of keeping cover through a window is therefore `1 − exp(−D / S)`, or one when `S = 0`. Multiplying the two window probabilities per ID and summing predicts **1,132.6** final holds in Zone 08 and **755.6** in Zone 18. The conditional standard deviations are 9.4 and 5.6 parcels. The simulated counts fall within one such deviation. This checks the implementation against its assumed probability law. Actual bed depths, scour and gold retention remain unverified.

## Separate the effect of later scour from differences in arrival

The [matched comparison](../../../outputs/wingdam_surveys/Cover.png) starts with those same 2,090 original grains, at the same positions and assigned depths on day 35, on the 2024 surface. Each later peak is the maximum disturbance between adjacent renewals, including day 71 in the first interval. We recomputed the two cover probabilities after changing **only the reach median used in the scour law**. The coarse proxy uses the gravel and cobble fractions. The mineral proxy incorporates fines. Both use the same [field descriptions](gravel/README.md) and hydraulic fields. All selected sites are wet at both peaks and exceed the exposed-grain restart criterion.

| Zone | Fixed day-35 group | Expected holds with coarse median | Expected holds with fines in median | Cover for 90% survival, coarse | Cover for 90% survival, with fines |
|---|---:|---:|---:|---:|---:|
| 08 | 1,284 | 1,133 (88.2%) | 733 (57.1%) | 51–76 mm | 203–211 mm |
| 18 | 806 | 756 (93.8%) | 441 (54.7%) | 36–74 mm | 208–231 mm |

The percentages here start on day 35. A different question is how many grains arrive and stay when the alternative is active from the outset. The [six-bed experiment](../../../outputs/wingdam_surveys/crossed/summary.csv) does that full rerun, using day 2 as its denominator.

The [reach table](../../../outputs/wingdam_surveys/observations/conditional_cover.csv) solves the same two-window equation for a specified survival probability using a bracketed root. The intervals span the occupied reaches. Choosing 90% defines a sensitivity diagnostic. It carries no field calibration. Under the mineral proxy all occupied reaches already reach the [scour cap](../../../docs/BED_STORAGE.md#surface-entrainment-and-sediment-exchange) in 1939. This truncation limits the estimate of scour where the gravel is most mobile. The threshold range is highly model-dependent. It cannot specify an actual burial depth.

## Reproduce

From the project root, regenerate the [six-row check](../../../outputs/wingdam_surveys/observations/sequence_physics.csv) using the archived calendar run, water fields and [identity table](../../../outputs/wingdam_surveys/sequence/identity.csv.gz).

```bash
python studies/wingdam/survey_update/sequence_physics.py
```

Columns starting with `final_` follow the same day-105 survivors through each window. The expected counts condition on the simulated day-35 population. They omit uncertainty in the terrain, water, gravel and source.
