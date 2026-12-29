# Terrain evidence for the Wingdam 2-D experiment

**Keep the June 2024 elevation grid unchanged as the reference case.** The sampled corridor contains no missing DEM cells. There is no clear evidence of a large blockage requiring a cut. Water depth during acquisition is unknown. An optional 0.30 m channel lowering tests one plausible error in the surface used as the bed.

Run `python studies/wingdam/hydro2d/terrain_audit.py` from the repository root. It reads the [projected reaches](../derived/network.csv), [elevation](../derived/elevation.tif) and two count rasters and reports static geometry checks without changing them. It runs independently of the flow solver. The figures below describe raster cells and interpolated terrain. They give no observed flood extent.

## Surface support

The [GeoBC acquisition summary](https://nrs.objectstore.gov.bc.ca/gdwuts/metadata/accuracy_rpts/2024/op24bmrs001_summary.pdf) identifies a Riegl VQ1560II, four point classes (1, 2, 7, 12), a non-vegetated 95% vertical accuracy specification of ≤19.6 cm and CGVD2013 heights. The [project preparation](../scripts/lidar.py) places the products on one 1 m grid in NAD83(CSRS) UTM 10N, EPSG:3157. The vertical specification cannot be applied as a submerged-bed error bound.

| Flat-ended buffer | Cell centres | Missing DEM cells | Zero class 2 returns | Zero class 1 or 2 returns combined |
|---|---:|---:|---:|---:|
| ±3 m | 17,340 | 0 | 446 | 29 |
| ±30 m | 172,665 | 0 | 19,057 | 226 |
| ±60 m | 344,514 | 0 | 40,563 | 543 |

All cells have count-raster coverage. Zero indicates no retained return in that cell. The median combined count in the ±3 m strip is 16 returns/m², versus 34 in the band between 3 and 30 m. Water, vegetation, scan geometry and classification can all affect these counts. A populated elevation cell with no class 2 point has no direct in-cell ground support in these retained point sets. Neither a ground-classified echo nor a smooth surface distinguishes a submerged bed from water, dry bar or interpolation. No wet/dry classification was assigned.

## Barriers and side boundaries

The route measures 2,881.26 m and the smoothed reference drops 36.844 m. Along the line, sampled bilinearly at roughly 1 m, the largest local rise above the lowest upstream elevation so far is 0.139 m at station 1,608.1 m. Retain these small variations. The DEM alone does not identify their origin.

As a second check, project every cell centre to the nearest route station. Interpolate the network's smoothed elevation along that station axis. Keep cells with DEM elevation no higher than the reference plus a common offset. Find a four-neighbour component joining the first and last 2 m of the central ±3 m strip. The smallest offset permitting a connection in either corridor is about **0.249 m** near station **686 m**. This is a geometric bottleneck relative to the smoothed profile, not the required depth to pass flow. Inspect it after mesh coarsening. There is no basis here to remove a bridge or breach an embankment.

| Offset above reference | Connected lateral cells, ±30 m | Connected lateral cells, ±60 m |
|---|---:|---:|
| 0.25 m | 4 | 0 |
| 0.50 m | 19 | 0 |
| 0.75 m | 103 | 0 |
| 1.00 m | 576 | 82 |
| 1.50 m | 1,185 | 371 |

A lateral cell touches the outside of the mask along an edge and lies more than 2 m from each terminal station. The two masks have 5,117 and 5,073 such cells. Counts refer only to cells on the through component. The wider corridor reduces contact. At +1 m, contacts on the ±60 m mask cluster at 100–200, 2,000–2,100 and 2,400–2,700 m. Check simulated depths near the side walls, especially in these intervals. Reflecting walls can redirect water that might otherwise escape. Extending terrain and comparing domains would test this bias.

## Inlet and outlet

The table uses the first and last straight reach directions, quarter-metre bilinear sampling across each perpendicular, and linear extrapolation of the end gradients. Negative offsets are on the right facing downstream. A +0.35 m span is the interval satisfying the terrain test above. The quarter-metre spacing does not increase the actual measurement resolution.

| Station (m) | Reference (m) | Minimum sampled elevation (m) | Offset at minimum (m) | +0.35 m span offsets (m) |
|---|---:|---:|---:|---:|
| −25, extended inlet | 961.136 | 961.136 | −12.00 | −18.50 to −3.00 |
| 0, study inlet | 961.003 | 960.941 | −7.25 | −11.00 to +3.25 |
| 2,881.26, study outlet | 924.159 | 924.133 | −2.50 | −10.25 to +12.00 |
| 2,897.26, extended outlet | 923.966 | 924.005 | +5.75 | −11.25 to +7.75 |

The unextended ±60 m footprint comes within 1.29 m of the DEM edge. The 25 m upstream and 16 m downstream extensions use a 1 m interior raster margin, removing 121.8 m² at the outer corner before 2 m simplification. The resulting footprint has no DEM gaps. The upstream low interval shifts laterally with station. At the outer inlet its +0.25 m interval is −18.25 to −3.75 m, so narrow centred source masks can bias injection. Near the downstream boundary the extended +1.00 m test also intersects an isolated strip at +16.25 to +17.00 m. A uniform stage there is a boundary assumption. Avoid interpreting local hydraulics near either end as independent observations.

## What can constrain a bed adjustment?

[ARIS 35071, printed p. 9, PDF p. 15](https://apps.nrs.gov.bc.ca/pub/aris/Report/35071.pdf/#page=15) describes approximately 0.30 m average creek depth much of the year and depths up to 1 m during snowmelt on the property. This qualitative description gives neither surveyed sections nor paired gauge readings. [ARIS 40787](https://apps.nrs.gov.bc.ca/pub/aris/Report/40787Z.zip/) records moderate flow at the [six sample sites](../bed_evidence/channel_samples.csv) in 2021, with no numeric water depths in the stream workbook. The two [1999 inventory sites](../bed_evidence/surveys.csv) have pool depths 0.63 and 0.75 m but are kilometres upstream and represent specific habitats. The [historical daily record](../flood_evidence/README.md) lacks stage. None establishes the water surface on the flight date.

For sensitivity, use the property description to choose a **maximum** lowering of 0.30 m. Taper it from the local low surface to zero at +0.35 m and limit it laterally using the reach-specific width proxy. This preserves higher terrain. It can still lower real bar surfaces or miss displaced channels. A lowered outlet stage changes downstream control as well, so compare the resulting runs as alternative boundary and terrain assumptions together. The 1 m snowmelt description provides no evidence for cutting a uniform metre from the entire channel. Independent channel surveys with contemporaneous water level, bed position and discharge would materially improve the experiment.
