# Apparent high-water banks from 1996 photography

[The provincial map](https://catalogue.data.gov.bc.ca/dataset/trim-water-lines) distinguishes both riverbanks at all 24 transects. The [1:20,000 TRIM specification, PDF p. 81](https://www2.gov.bc.ca/assets/gov/data/geographic/topography/trim/digital_baseline_mapping_specifications20.pdf#page=81) defines these banks by the apparent high-water mark, using signs of repeated water action in soil and vegetation. The span can include dry bars. No stage, discharge, submerged elevation, particle size or flood return period is attached to it.

| Zone | Sections | Median mapped span | Span range | Model axis between the banks |
|---|---:|---:|---:|---:|
| 08 | 12 | 20.65 m | 15.2–25.1 m | 11 of 12 |
| 18 | 12 | 13.50 m | 11.4–17.2 m | 12 of 12 |

The apparent high-water corridor was generally wider in Zone 08 along these sections. Its twelfth section places the modern model axis about 1.6 m outside the 1996 pair. That offset is small compared with mapping tolerance. It cannot establish channel migration. The medians summarize [derived spans](sections.csv) rounded individually to 0.1 m. Extra digits support reproducible comparisons.

## Provenance

Seven relevant lines in sheet 093H001 have `X_CAPTURE=photogrammetric`. The imagery source fields `ASRC_YEAR/MNTH/DAY` give 13 July 1996. The database admission fields `ADMIT_YEAR/MNTH/DAY` give 8 February 1999. The [BC Energy Regulator's TRIM metadata, p. 2](https://www.bc-er.ca/files/gis/GEO_LEGACY_2D_TRIM_ECOLOGY_LN_METADATA.pdf#page=2) explains this distinction for the common year fields. The provincial photo index also returns local frames 197 and 208 on [the 13 July flight roll BCB96013](https://openmaps.gov.bc.ca/thumbs/logbooks/1996_v1/roll_pages/bcb96013_1.jpg). This corroborates the date. We have no link assigning a particular frame to a bank vertex.

The [left-bank definition, p. 203](https://www2.gov.bc.ca/assets/gov/data/geographic/topography/trim/digital_baseline_mapping_specifications20.pdf#page=203) gives `GA90000110`, and the [right-bank definition, p. 205](https://www2.gov.bc.ca/assets/gov/data/geographic/topography/trim/digital_baseline_mapping_specifications20.pdf#page=205) gives `GA90000120`. Sides are relative to the downstream direction. The feature descriptions mention a 20 m mapping criterion. We retained the actual mapped intersections, including wider sections. The data return two-dimensional vertices, `ELEVATION=0` and null `X_ACCURACY`. Zero supplies no usable height here.

[Section 4.1.3, p. 19](https://www2.gov.bc.ca/assets/gov/data/geographic/topography/trim/digital_baseline_mapping_specifications20.pdf#page=19) sets a target of 90% of well-defined planimetric features within 10 m. This is a general map specification. The precision of these individual banks and the degree of shared displacement between them are unknown. Several transects intersect the same features, so 12 widths do not represent 12 independent surveys. Use them as context for the modeled extent at higher flows. They cannot calibrate a particular day's wetted width.

## Method and checks

[check.py](check.py) reconstructs the [model route](../../derived/network.csv) in NAD83(CSRS) UTM zone 10N, EPSG 3157. Sections are at midpoints of 12 equal subdivisions of each zone. The tangent joins points 15 m upstream and downstream. The unit normal `ux,uy` points toward the left bank. A 140 m section extends from 70 m right to 70 m left of the model coordinate `x_m,y_m`. The endpoints `x0_m,y0_m,x1_m,y1_m` are model section endpoints. The last six sections in each zone match [the optical transects](../rock/technical.csv).

The source check transforms the query's EPSG 26910 coordinates to EPSG 3157 with PyProj. It requires one distinct intersection per bank and orders their signed offsets from right to left. Their difference gives `bank_span_m`. Their mean gives `midpoint_offset_m`, positive to the left. The unrounded offsets determine `contains_axis`. Source feature references are recorded in `right_id` and `left_id`.

Run from this folder with GoldFlow installed.

```sh
python check.py
python check.py --download
python check.py --source original-response.json
```

The first command verifies the distributed calculations offline against the model layout and recomputes the summary. The next two independently remeasure spans using either the public service or a locally saved response. Append `--write` to either source check to rebuild the derived table. [The source manifest](source.json) records request URLs, original SHA-256 hashes and the query timestamp. The reproducible digest excludes response links and timestamps, sorts features by source ID and preserves the returned coordinates and attributes. The check fails on partial or changed data.

© Province of British Columbia. The [catalogue record](https://catalogue.data.gov.bc.ca/api/3/action/package_show?id=a0b015b3-3ae0-4244-801e-d95e1e4615d2) marks TRIM Water Lines **Access Only**. The [provincial terms](https://www2.gov.bc.ca/gov/content?id=1AAACC9C65754E4D89A118B875E0FBDA) apply. Only computed section metrics, model geometry and provenance are included. The check reads source lines in memory without redistributing the original geometry or photography.
