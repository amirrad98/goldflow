# A June 1987 current-meter survey at Wingdam

Environment Canada measured **3.95 m³/s upstream and 4.70 m³/s downstream of the property on 16 June 1987**. The difference was +0.75 m³/s, or +18.99% relative to the upstream reading. This independent visit documents a potential limitation of the spatially uniform discharge assumption. There is no basis to apply a 19% correction to the 1938–40 records.

![Estimated field sites relative to Zones 08 and 18](locator.png)

## Field record

The source is B. Godin, Environment Canada, Pacific and Yukon Region, January 1988, [*Baseline water quality monitoring at the Wingdam gold placer property, June 16, 1987*](https://publications.gc.ca/site/eng/9.889815/publication.html), catalogue En40-936/1988E-PDF. The [methods on PDF p. 4](https://publications.gc.ca/collections/collection_2020/eccc/en40/En40-936-1988-eng.pdf#page=4) identify a Marsh-McBirney 201 portable current meter and a Hydrolab 4041 indicator with 4021 sonde. [Table 1, pp. 6–7](https://publications.gc.ca/collections/collection_2020/eccc/en40/En40-936-1988-eng.pdf#page=6) describes the sites. We transcribed [Table 2, p. 7](https://publications.gc.ca/collections/collection_2020/eccc/en40/En40-936-1988-eng.pdf#page=7) into [field.csv](field.csv), retaining blank entries and reporting µmho/cm as the equivalent µS/cm.

| Site | Watercourse and setting | Reported discharge (m³/s) | Water temperature (°C) |
|---|---|---:|---:|
| 1 | Everton Creek, tributary upstream of the property | 0.01 | 8.0 |
| 2 | Lightning Creek, above the property, placer activity | 3.95 | 9.5 left and centre |
| 3 | Lightning Creek, below the property, small side channel | 4.70 | 11.0 left, centre and right |
| 4 | Lightning Creek, 6.8 km below property | Unmeasured | 13.0 left, centre and right |

Each gauged site has **one flow value**. At sites 2 and 3 the table prints discharge on the centre row, with units of volume per time. Temperature and chemistry vary by sampling position. The report gives no measurement times, repeat discharges, accuracy bounds, gauged widths, verticals, velocities, cross-sectional areas, depths or stage datum. Inclusion of the side channel in the measured flow is unclear.

The author noted inflowing groundwater wells and reported no intervening tributaries. The later Freshwater Atlas maps first-order unnamed stream mouths at model stations near 1,404 and 2,338 m, and near site 2 at 662 m. Whether they flowed in 1987 is unknown. Everton enters above site 2 on the sketch. No measurements separate well discharge, tributaries, natural groundwater exchange, timing effects or gauging error. The paired measurements are useful for testing sensitivity to different flows. They cannot identify the gain or its position within either zone.

## How far do the observations locate the sites?

[Figure 1, p. 5](https://publications.gc.ca/collections/collection_2020/eccc/en40/En40-936-1988-eng.pdf#page=5) shows site 2 below Everton Creek and site 3 above Ramos Creek. The sketch has no coordinate grid. Our map uses the mouths in [BC Freshwater Atlas stream networks](../../sources.json), © Province of British Columbia under the [Open Government Licence – British Columbia](https://www2.gov.bc.ca/gov/content?id=A519A56BC2BF44E4A008B33FCF527F61). [atlas.csv](atlas.csv) preserves just the relevant portion of Lightning Creek and six mouth vertices, in EPSG 26910. The script transforms them into EPSG 3157. Mouth feature IDs are 700871633, 700873222 and 700873540 for Everton, Ramos and Wingdam. Unnamed mouths are 700871685, 700872558 and 700872768.

We digitized dot centres and stream junctions manually. The primary similarity fit uses Everton and Ramos because they bound the sites and give 3.490 m/pixel, close to the 3.492 m/pixel marginal scale. It misses the third mouth by 286 m. A site dot spans roughly 130 m on the map. Two alternative fits show the effects of choosing other controls. The [position checks](positions.csv) list **estimated map points** under all three fits. No field point has been snapped to a model cell.

| Control mouths | Site 2 nearest model station (m) | Site 2 lateral offset (m) | Site 3 downstream of outlet along atlas (m) | Site 3 lateral offset from atlas (m) |
|---|---:|---:|---:|---:|
| Everton + Ramos | 660 | 11 | 251 | 85 |
| Everton + Wingdam | 672 | 10 | 473 | 20 |
| All three | 660 | 9 | 365 | 44 |

Signed atlas distances increase downstream from the projection of the model outlet. The sites likely bracket both zones. The spread among fits describes sensitivity to registration only, with no statistical uncertainty bounds. A rough 3,200 ft description of site 3 (975 m) conflicts with nearby atlas elevations around 926–930 m. We exclude that figure from all elevation calculations. Site 1 lies on a tributary. Site 4 has no measured discharge and falls well beyond this study.

## Checks and reproduction

With the project installed, run from this folder.

```sh
python register.py
python locator.py
```

The first command checks the transcription, map scale and source-derived geometry, then compares the computed locations with the distributed table. If the original `../../raw/fwa.geojson` is present, its payload must match the source manifest. Use `--write` to regenerate the atlas subset and positions with that source. The second command redraws the locator with optional Matplotlib.

For the original federal publication use the catalogue's PDF link. The file retrieved 29 December 2026 UTC has SHA-256 `bc2be8a53a477b12fb1963a6f8b1798722e728ca620198c32f77c5d2234df9b6`. Check it with `python register.py --pdf report.pdf`. To inspect the digitization coordinates in [register.py](register.py), render the two crops with Poppler. Coordinates start at each crop's top left. The scale's 0 and 3,000 m ticks are around (93,982) and (81,123).

```sh
pdftocairo -png -f 5 -l 5 -singlefile -r 360 -x 750 -y 210 -W 1090 -H 940 report.pdf sites
pdftocairo -png -f 5 -l 5 -singlefile -r 360 -x 2700 -y 130 -W 240 -H 1050 report.pdf scale
```

The report does not identify a co-location with Water Survey of Canada station **08KE004**. No public 1938–40 field section for that station was verified. The [Water Survey FAQ](https://wateroffice.ec.gc.ca/contactus/faq_e.html) distinguishes field-visit observations from its published data. [Technical Bulletin 111, §4.1](https://waves-vagues.dfo-mpo.gc.ca/library-bibliotheque/140989.pdf#page=14) describes gauging depths and velocities in general. Neither source confirms that original Wingdam sheets survive. The [federal hydrometric information service](https://www.canada.ca/en/environment-climate-change/services/meteorological-service-standards/publications/hydrometric-data-information/chapter-3.html) is the contact for any surviving cross-sections, field notes, rating history or station sketches.
