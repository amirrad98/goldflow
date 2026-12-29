# Sensitivity to triangle boundaries

The strongest concentration in the direct-path model depends heavily on how that model stops a grain at a cell boundary. **Zone 05 needs particular caution.** The test below uses seed 42026, the 1939 discharge sequence and its two repeats. Counts refer to the same previously moving parcels at rest from the end of day 2 through day 105. They exclude every restart, even a restart followed by a stop in the same zone.

| Location | Continuously at rest | At a triangle edge | Occupied cells | Most in one cell |
|---|---:|---:|---:|---:|
| Zone 05, 0.576–0.720 km | 123 | 108 | 24 | 24 |
| Zone 08, 1.008–1.153 km | 60 | 0 | 55 | 2 |

The [tracker](README.md#two-different-ways-to-move-the-grains) uses one local shear per triangle. A moving grain can halt exactly on entering a triangle that falls below its mobility threshold. Across the full corridor, **75 of 685** continuous residents never encountered a wet-cell stress above their exposed-grain threshold after day 2. All 75 lie on four shared edges in Zone 05, between stations 612.2 and 620.5 m. The four receiving cells cover 24.99 m² in total. Their combined area describes the numerical grid. It gives no estimate of a deposit's footprint.

## Two checks at fixed positions

1. **Use both sides of the edge.** For each day with both cells wet, take the arithmetic mean of the two stress magnitudes. All four pairs stayed wet for all 103 days after the anchor. Among those 75 parcels, the mean exceeded the grain threshold at least once for 47 during days 3–35, including 44 with no modelled cover at an exceedance. The other 28 first crossed the threshold on day 36, when the replay returned abruptly to the initial low discharge. Across days 3–105, all 75 crossed and 68 did so while uncovered. These are checks on an end-selected group. They exclude parcels that had already restarted.
2. **Use another grid or bed.** Hold each position fixed in EPSG:3157 and sample all 29 distinct daily mean discharges. On the coarse grid all 75 exceeded at least once, including 63 at 49.3 m³/s. Only 73 were wet at all 29 flows. The reference grid and the lowered-bed case both gave zero exceedances among these 75. See the [grid comparison](../../../outputs/wingdam_cycles/face_subcritical.csv) for all four water simulations.

On the finer mesh, all 75 positions were wet at all 29 discharges. Of these, 48 exceeded threshold at least once. Only one did so at the largest discharge. A local maximum in shear need not coincide with peak flow. The [local shelter comparison](SHELTER.md) quantifies this effect over the continuously connected bed.

An exceedance identifies a potential change to the mobility test. These checks keep the original positions and cover histories fixed. They cannot say where a rerouted parcel would stop, whether a stochastic pickup would occur, or whether any gold is present. Zone 08 has less evidence of this specific boundary effect. It remains sensitive to other unmeasured conditions, including source locations and gravel texture.

## Reproduction and conventions

Run `python studies/wingdam/scripts/face_audit.py` from the repository root after generating the primary 2D paths and all four 1939 hydraulic cell archives. It reads the original and lowered-bed cell IDs only after matching their horizontal geometry. On a different grid, a point must match exactly one triangle within 10⁻⁷ m. Ambiguous or missing assignments have cell −1 and blank stress. The same tolerance identifies original edge stops and omits vertex ties from two-sided comparisons. This tolerance accommodates floating-point roundoff only.

Wet means depth greater than 0.02 m with connectivity to the model feed. Dry or unsupported samples remain missing. Only wet stresses contribute to maxima and strict threshold comparisons. The audit verifies that travel distance, position, cell and cumulative restart count stayed unchanged. It projects positions onto the study centreline and checks the 20 zone totals against the path archive.

* [Resident IDs](../../../outputs/wingdam_cycles/face_residents.csv) give distances to edges, receiving and neighbouring cells, exposed-grain critical stresses, wet-day counts and two-sided tests. Interior points have no two-sided samples.
* [Zone counts](../../../outputs/wingdam_cycles/face_zones.csv) summarize all continuous residents. The mean-above columns count parcels with at least one two-sided exceedance.
* [Fixed positions](../../../outputs/wingdam_cycles/face_grids.csv) list the original or remapped cell and 29 shear values in Pa per resident and case. Divide the numeric discharge code by 100 to recover m³/s.
* [Rerouted comparison](../../../outputs/wingdam_cycles/contour_zones.csv) records 16-seed mean counts and example face stops after changing the stress field and allowing each grain to follow its own route. See [the two stress treatments](README.md#moving-the-threshold-off-cell-edges).
* [Always-subcritical subset](../../../outputs/wingdam_cycles/face_subcritical.csv) summarizes the 75 parcels selected by the original receiving-cell criterion. The peak column refers to the highest discharge. The peak local shear may occur on another day.
