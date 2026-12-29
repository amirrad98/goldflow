# Water surface, submerged terrain and coverage checks

## What was available

The public searches did not locate modern soundings, a surveyed thalweg or a paired water level at either zone. The [query list](queries.json) and [checksums, counts and offsets](coverage.csv) record the searches. This is a statement about the sources screened. Private surveys, paper archives or observations under another programme may exist.

* The [Canadian Hydrographic Service NONNA](https://open.canada.ca/data/en/dataset/d3881c4c-650d-4070-bf9b-1e00aabf0a1d) 10 m and 100 m coverage polygons miss both zones. In NAD83(CSRS) UTM 10N the nearest footprints are approximately 208–209 km and 180–181 km away, respectively. Distances to these remote polygons are screening values. The 2019 federal BC Riverine Floodplain extent ends more than 26 km away. No national elevation mosaic was downloaded.
* The provincial surveys layer returned **Wingdam Lake**, over 1.7 km away. Neither the lake bathymetry layer nor the transport structure layer provided river sections here. A nearby CABIN record belongs to another river. The [additional BC and satellite checks](../water/README.md) cover field stations, ICESat-2 and seismic profiles.
* [Station 08KE004](https://wateroffice.ec.gc.ca/report/data_availability_e.html?parameter_type=Level&station=08KE004&type=historical) lists no archived daily level. All 337 available daily discharge records have empty level fields. The [flow availability page](https://wateroffice.ec.gc.ca/report/data_availability_e.html?parameter_type=Flow&station=08KE004&type=historical) shows the gaps. These records cannot set the waterline on a later image. Two BC TRIM and Digital Road Atlas [crossings](crossings.csv) agree to 0.03 m along the route, likely reflecting common mapping. The crossing near 273 m supports the [upstream card placement](../gravel/README.md).
* [Water and historical graphics](../water/README.md) and [optical checks](../rock/technical.md) describe what can and cannot be extracted from the project maps. The most direct quantitative depth information was an **upstream** 1995 habitat card. The conversion from a habitat description to a possible bed shape remains a modelling choice.

### Where a missing section could be held

The [Water Survey of Canada FAQ](https://wateroffice.ec.gc.ca/contactus/faq_e.html) places field visits among auxiliary records seldom published online. [Technical Bulletin 111](https://waves-vagues.dfo-mpo.gc.ca/library-bibliotheque/140989.pdf#page=14) describes the kinds of point measurements that could be useful. A request through [ECCC’s hydrometric inquiry service](https://www.canada.ca/en/environment-climate-change/services/meteorological-service-standards/publications/hydrometric-data-information/chapter-3.html) could ask whether 1938–40 station notes, cross-section chainages and depths, benchmark elevations, rating tables or gauge-movement logs survive for 08KE004. The published coordinate projects near station 987 m but lies 79 m from the route. Original survey ties would be essential. We have no confirmation these historical field sheets survive.

## Rechecking the point cloud

The two [GeoBC tiles](https://catalogue.data.gov.bc.ca/dataset/d08b2795-d192-4377-8056-eccef50296e6) from 8 June 2024 contain **238,264,113 points**. Their header identifies a Riegl VQ-1560 II. The [instrument specification](https://www.gtbi.net/wp-content/uploads/2021/06/riegl-vq-1560-ii_folleto%28EN%29.pdf#page=9) gives a near-infrared wavelength of 1,064 nm. A ground classification in water can represent specular reflection or processing choices. The supplied files do not distinguish submerged bed from water surface. No bathymetric correction is inferred from intensity or return count. For background on water detection in topographic LiDAR, see [the return-intensity study](https://doi.org/10.1002/2015WR018021).

[returns.py](returns.py) reads both files in chunks, verifies the original hashes and extracts class 1 and 2 returns in the rasterised 40 m corridor. [Counts](instrument.csv) include 928,436 class 2 points there. [support.py](support.py) checks occupied 1 m pixels against the study count grid. It assigns each ground return to the nearest of 580 transect centres, retaining points within 3 m along and 25 m across that transect. [Flight lines](strips.csv) show why raw intensities cannot be pooled as a depth calibration. Central returns in Zone 18 have median intensities around 851–855 near nadir and 253 on steeper passes.

In the central ±4 m, the [single-echo fraction](bands.csv) is 99.3% in Zone 08 and 98.5% in Zone 18. Across offsets of 9–15 m these fall to 32.0% and 19.8%. The [1 m bins](profile_bins.csv) and [connected strips](single_strips.csv) test how much of this pattern resembles an open channel. We count bins outward from the axis while median elevation stays between −0.35 and +0.35 m from the low profile and the single-return fraction over three adjacent bins exceeds a threshold. Bins without elevations break the strip. The alternate upper limit is +0.20 m.

| Minimum single-return fraction | Zone 08 median | Zone 18 median |
| --- | ---: | ---: |
| 50% | 16 m | 13 m |
| 75% | 14 m | 11 m |
| 90% | 13 m | 9 m |

Each zone has 29 sections. The two elevation limits give the same medians. Exposed gravel, vegetation and scan geometry also affect these widths. The [image transect comparison](../measurements.py) uses the nearest strips to six image lines per zone, so those medians can differ from the whole-zone values. The strips never set bed elevation, stage or wetness in ANUGA.

## Three treatments on the same triangles

1. **Point sample** reproduces the earlier elevation at each triangle centre, for comparison.
2. **Area mean**, the reference here, treats each observed 1 m terrain pixel as constant over its footprint. [Triangle means](../../../../src/goldflow/terrain/footprint.py) intersect every overlapping pixel and weight it by its actual horizontal overlap. The method preserves integrated elevation over complete triangles and checks coverage. It avoids choosing one pixel for an entire triangle. It cannot recover the submerged bed.
3. **Profile test** subtracts a bounded hypothetical depression before computing area means. [The script](../relief.py) uses the projected widths of sections G and I and the 1995 wetted width, interpolates linearly with distance and holds endpoint widths outside those controls. It averages the two halves of each historical drawing, scales the largest value to one and blends G and I along the creek. The maximum cut is 0.30 m, the upstream card's average maximum riffle depth. A taper decreases from full strength at the smoothed low profile to zero 0.35 m above it. [Widths](relief_width.csv) refer to this test before tapering. No drawing supplies an absolute datum or a mapped submerged surface.

As a plausibility check only, [drawing_check.csv](drawing_check.csv) gives Manning normal discharge from each literal drawing using the drop between drawn waterlines, section area, wetted perimeter and assumed n = 0.045. Nominal readings imply roughly 54 and 29 m³/s. Varying a pen width changes both substantially. This exercise does not establish the discharge at either section.

The low-flow check uses the observed September 1938 range, median and unflagged median to ask how the alternatives behave at low water. The 1995 field card, 2014 photograph, undated aerial and 2024 LiDAR have no matching flow record. Differences between simulated, visible and drawn spans cannot calibrate a unique correction. Width across all connected water and width through the axis are reported separately.

## Reproduction

Run from `studies/wingdam` with the GIS and hydraulic extras. The [original study manifest](../../sources.json) records source URLs, licences and hashes. Full checks need the original station GeoJSON, federal extent and LiDAR tiles in `raw/`. Requests in [queries.json](queries.json) are from 28 December 2026. The federal data use the [Open Government Licence – Canada](https://open.canada.ca/en/open-government-licence-canada), provincial open layers use the [Open Government Licence – BC](https://www2.gov.bc.ca/gov/content?id=A519A56BC2BF44E4A008B33FCF527F61). Check each supplier's terms before redistributing originals.

```bash
python survey_update/terrain/catalog.py --fetch
python survey_update/terrain/returns.py
python survey_update/terrain/support.py
```

For an offline replay of the strip thresholds from the saved bins, run `python survey_update/terrain/support.py --offline`. The [study instructions](../README.md) cover rebuilding the actual hydraulic fields.
