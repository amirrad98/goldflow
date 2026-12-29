# How much shelter would an already lodged grain need?

**The largest discharge did not always produce the largest local shear.** On the main flow grid, 21.1% of the area connected at every simulated flow had its highest shear at a daily mean below 49.3 m³/s. The proportion was 55.0% in Zone 05 and 5.3% in Zone 08. Looking only at the highest discharge would miss some of the more demanding local conditions.

This is a threshold calculation for a hypothetical grain already fitting inside an uncovered slot. The [six channel observations](../bed_evidence/README.md) establish no local slot geometry. We assigned **no bedrock capture** to the [Lightning Creek particle runs](../CYCLES.md). A low required reduction establishes neither a fracture nor a deposit.

## Results on the continuously wet part of the model

Of 116,185 m² connected at least once, 57,104 m² (11,141 triangles, 49.1%) remained connected at every discharge. This narrower footprint excludes the intermittently flooded margins. The percentages below describe modelled plan area on that footprint. They cannot estimate occupied area or gold survival.

| Gold diameter | Critical shear | Required reduction, median [10th–90th percentile] | With linear interpolation | Median of the 193 reach estimates |
|---|---:|---:|---:|---:|
| 0.05 mm | 0.642 Pa | 99.31% [98.18–99.61] | 99.29% [98.48–99.59] | 99.33% |
| 0.1 mm | 0.799 Pa | 99.14% [97.73–99.51] | 99.12% [98.11–99.49] | 99.17% |
| 0.5 mm | 2.905 Pa | 96.86% [91.77–98.24] | 96.79% [93.13–98.14] | 96.99% |
| 1 mm | 7.472 Pa | 91.93% [78.82–95.47] | 91.74% [82.33–95.21] | 92.24% |
| 3 mm | 29.442 Pa | 68.18% [16.53–82.13] | 67.47% [30.37–81.11] | 69.44% |

For a 3 mm grain, the estimated median is similar across methods, but the lower tail depends strongly on how stress is interpolated. The reach result takes a simple median across reaches after averaging local shear by forward flow and then finding the maximum over time. The other columns take the local maximum first, then weight by plan area. The two calculations have different spatial coverage and denominators.

| Zone | Screened area | 3 mm reduction, median [10th–90th] | With linear interpolation | Area peaking below 49.3 m³/s, cell / linear |
|---|---:|---:|---:|---:|
| 05 | 3,368 m² | 62.7% [0.0–85.2] | 62.8% [0.0–84.2] | 55.0% / 48.2% |
| 08 | 3,149 m² | 64.6% [19.7–76.6] | 63.0% [36.0–75.0] | 5.3% / 1.1% |
| 18 | 2,836 m² | 61.3% [19.2–72.6] | 59.7% [30.4–71.6] | 5.0% / 3.1% |

Small differences between nearly equal discharges can change the flow assigned to a peak. In Zone 05, 43.7% of screened area still peaked below 48.1 m³/s and 15.0% at or below 22.4 m³/s using cell values. The 2D model has considerable [grid sensitivity](FACES.md) at this bend. The spatial percentiles describe variation across triangles within a calculation. They are not confidence limits.

## Method and data fields

1. Use the [main mesh](../../../outputs/wingdam_cycles/flow/cells.npz) with 29 steady solutions for the [35-day spring 1939 window](../flood_evidence/README.md). Every triangle in the screen passes the wet-depth criterion and belongs to the shared-edge component connecting both interior model cuts at **all** flows. We keep the entire area of a triangle in the zone containing its projected centroid station. No unsampled discharge or intervening flood stage is inferred.
2. For the cell calculation use the archived Manning stress magnitude. For the alternate calculation assign each node the area-weighted mean of its incident connected triangles at each discharge. The mean of the three nodal values is the linear field at the triangle centroid. Project using the full connected area at each flow before selecting the persistent wet footprint. Both calculations share the same [hydraulic assumptions](README.md). Linear interpolation cannot establish actual within-cell stresses.
3. For each triangle find the largest stress over all solutions, independently for each method. In an exact tie use the largest discharge attaining that stress. Repeating an identical discharge sequence leaves these maxima unchanged. For critical stress τc and peak stress τmax, the minimum percentage reduction is **100 × max(0, 1 − τc / τmax)**, defined as zero for zero stress. For example a 64.6% reduction leaves 35.4% of the local stress acting on the grain. This calculation assumes constant shielding, no overlying sediment and no extra pivot resistance. Exceeding the threshold permits pickup in the model. Actual escape would also depend on the duration of exposure and the [restart rate](../../../docs/BED_STORAGE.md).
4. [Triangle results](../../../outputs/wingdam_cycles/slot_cells.csv) use zero-based `cell` IDs in the main archive and one-based reporting zones. `peak_pa` and `peak_q_m3_s` refer to the same flow. `reduction_0p05mm_pct` denotes 0.05 mm, and the other suffixes use the same convention. The `linear_` prefix selects the interpolated calculation.
5. [Zone summaries](../../../outputs/wingdam_cycles/slot_zones.csv) give one row per zone and grain size. A percentile is the first value where cumulative triangle area reaches the indicated fraction. `off_peak_area_pct` weights the area where local peak stress strictly exceeds stress at the largest discharge. The same area is repeated for each grain size. Select one size before adding areas.

## Checks and use

From the repository root run `python studies/wingdam/scripts/slot_cells.py` after generating the main path and reach results. The script checks the projection and reach file identity, verifies the [critical stresses](../../../outputs/wingdam_cycles/rock_screen.csv) against the particle configuration, checks connected counts, recomputes shear from momentum and depth and independently evaluates centroid interpolation using a sparse incidence matrix. It also checks stress integrals at every flow, attenuation at each cell, area percentiles and totals across zones.

The daily means and terrain are from different periods. [Mapped widths](WET_WIDTHS.md) gave only five comparison sections in Zone 05 and none in Zones 08 and 18. Before using the estimates to design a field test, verify the wetted outline, bathymetry and shear at several flows. Record the locations, cover, aperture and free depth of any exposed slots. A separate survey of sheltered flow and repeat tracer recovery would be needed to evaluate capture, burial and escape.
