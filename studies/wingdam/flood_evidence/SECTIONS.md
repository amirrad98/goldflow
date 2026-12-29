# How much does modeled shear change if the section widens?

This sensitivity keeps all 193 reach endpoints, gradients and roughness values fixed. The comparison uses [2024 LiDAR-derived cross sections](../derived/cross_sections.csv) and [1939 daily discharge pulses](README.md). The reference calculation keeps the width measured at the +0.35 m terrain threshold throughout. At the largest recorded daily mean, allowing widening drops median modeled shear about 17% from 125.90 to 104.36 Pa. **The difference measures sensitivity to assumed geometry. Neither calculation reconstructs the inundation extent or water levels of 1939.**

| Daily mean (m³/s) | Top width (m) | Flow area (m²) | Wetted perimeter (m) | Depth (m) | Speed (m/s), fixed → widening | Shear (Pa), fixed → widening | Reaches above last usable band |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 21.3 | 21.23 | 12.37 | 21.76 | 0.688 | 1.831 → 1.722 | 78.38 → 73.16 | 0 |
| 49.3 | 26.26 | 22.21 | 26.88 | 1.108 | 2.510 → 2.220 | 125.90 → 104.36 | 58 |
| 22.4 | 21.43 | 12.78 | 21.95 | 0.707 | 1.866 → 1.753 | 80.68 → 74.96 | 1 |

Each entry is an unweighted reach median. Geometry columns refer to the widening experiment. Baseline median width is 18 m. Multiplying separate medians need not reproduce discharge.

## Geometry and calculation

1. Use the connected spans at +0.20, +0.35, +0.50, +0.75, +1.00 and +1.50 m above the local low terrain statistic defined in [channel.py](../scripts/channel.py). Take a centred seven-transect median per level requiring at least four finite spans, then average the two estimates straddling each reach midpoint. The +0.35 m results must agree with the reference CSV. No regional or synthetic widths are inserted.
2. A flat proxy base at relative elevation zero closes the section. Its width equals the +0.20 m span and stays constant to +0.20 m. **There is no bathymetry.** Elevation zero is a terrain statistic that can reflect water or interpolation. No surveyed depth is implied. Above that level assume symmetric banks and interpolate width linearly between usable levels.
3. Starting with area zero and perimeter equal to the base width, a layer of thickness d, lower width w and total widening Δw adds d(w + Δw/2) to area A and √(4d² + Δw²) to wetted perimeter P. Exclude the free surface. With R = A/P, use Brent's method to solve Q = A R^(2/3) √S / n in SI units, then compute mean U = Q/A and mean boundary stress τ = ρgRS. At Q = 0 set depth, speed and stress to zero. The implementation assumes one velocity and resistance zone. Actual overbanks can have distinct roughness, dead storage and differential flow, as discussed in the [USACE conveyance guidance](https://www.hec.usace.army.mil/confluence/rasdocs/ras1dtechref/6.5/theoretical-basis-for-one-dimensional-and-two-dimensional-hydrodynamic-calculations/1d-steady-flow-water-surface-profiles/cross-section-subdivision-for-conveyance-calculations).
4. Hold width constant after the last measured level, before a missing or decreasing span, or before an abrupt expansion that could give multiple Manning roots. For each linear band test 5wP > 2A dP/dh at its lower edge. This is the condition for increasing A^(5/3)/P^(2/3). Its left side minus its right side increases within a widening band because its derivative is 5P dw/dh + 3w dP/dh. Reaches 113–115 fail the test on entering the +0.75 to +1.00 m band. Reach 40 lacks sufficient +1.00 m support. Across all reaches the last usable levels are +0.75 m (4), +1.00 m (50) and +1.50 m (139).
5. For 27 April–31 May 1939, 198 of 6,755 reach-days extend above the last usable level. These cases concentrate at the largest flows, when results are most sensitive to unresolved floodplain conveyance. Relative depth above a proxy floor is distinct from hydraulic depth A/top width. Do not use this calculation to delineate flood hazards, infer bankfull discharge or calibrate local grain shear.

## Reuse and verification

From the repository root, pass the original Wingdam network to the study-specific solver. The input network remains unchanged.

```python
from studies.wingdam.flood_evidence.sections import field, geometry

flow = field(network, 49.3)
width_m, area_m2, wetted_perimeter_m = geometry(network, flow.depth_m)
```

Run `pytest -q tests/unit/test_wingdam_sections.py`. Three tests check the lowest bands against analytic shapes, low-stage agreement with a rectangular solver, flow and shear closure at every distinct discharge in the 35-day sequence, increasing depth, dry flow and rejection of mismatched geometry. These checks establish numerical consistency only.
