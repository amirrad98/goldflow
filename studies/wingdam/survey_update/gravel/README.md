# What supports each gravel estimate?

**Zone 08 has one field description on a longitudinal bar. Zone 18 lies between two bars with matching reported size percentages, but different boulder descriptions.** A newly located 1995 fisheries survey adds an upstream observation. It supplies no direct depth or sediment measurement in either zone.

![Locations of the creek observations, raw size classes and two possible locations for the 1995 survey](Gravel.png)

[2021 field observations](observations.csv) · [1995 field cards](cards.csv) · [Station and zone distances](proximity.csv) · [Model inputs by zone](sensitivity.csv) · [Sources and checksums](sources.json)

## Field evidence near Zones 08 and 18

Distances run downstream along the [2,881 m model centreline](../../derived/network.csv) in NAD83(CSRS) / UTM 10N (EPSG:3157). Each zone spans 1/20 of the line. Distances below are rounded to reflect approximate placement.

| 2021 sample | Distance to zone along the channel | Cobbles | Pebbles | Sand | Silt + clay | Organics | Boulders |
|---|---|---:|---:|---:|---:|---:|---|
| 59503 | In Zone 08 at station 1,125 m | 40% | 30% | 10% | 10% | 10% | Many |
| 59506 | 166 m upstream of Zone 18 | 40% | 20% | 20% | 10% | 10% | Many |
| 59507 | 52 m downstream of Zone 18 | 40% | 20% | 20% | 10% | 10% | Few |

Sample 59503 lies 1.7 m from the model line. The shortest straight-line distances from 59506 and 59507 to the Zone 18 segment are 159 m and 49 m. The counts behind *Few* and *Many* are unknown. Sample 59503 reports 60% rounded and 20% platy or flat material, compared with 40% and 40% at both sites bracketing Zone 18. These are site texture descriptors. No gold shape, boulder fraction, void space, roughness or fracture density is assigned from them.

We checked all 173 rows of the [ARIS 40787 attachment](https://apps.nrs.gov.bc.ca/pub/aris/Report/40787Z.zip/) against the [earlier site selection](../../bed_evidence/README.md). The six retained rows come from `Spreadsheets/Stream Samples Assay Complete 2021.xlsx`, sheet `survey_0`, Excel rows 54 and 99–103. Columns V–Y supply the additional shape fields. Blank angular percentages on 59504 and 59506 remain missing. All six sites record no exposed bedrock and possible contamination. Five are bars and one is a vegetation trap. This sampling favours depositional settings. The [report, §6.1.1](https://apps.nrs.gov.bc.ca/pub/aris/Report/40787.pdf/#page=35) does not establish the percentage basis or a measured grading curve. Assays and panning results are excluded.

The primary stationing uses the report's NAD83 / UTM 10N convention for East and North. Using spreadsheet x and y as WGS84 places 59503 at station 1,120 m, still in Zone 08. It moves 59506 outside the half-width buffer. In that alternative, site 59505 has the same reported percentages and becomes the next upstream observation. Agreement across these interpolations does not verify the actual bed in Zone 18.

## An independent historical survey

Imhof and Sutherland's [1996 fisheries inventory, EcoCat 7460](https://a100.gov.bc.ca/pub/acat/public/viewReport.do?reportId=7460) includes three Lightning Creek mainstem sites. [Table 3 in the report](https://a100.gov.bc.ca/pub/acat/documents/r7460/FishHabitatInventoryofSwiftRvrWatershed1995-CA964_1153506872578_373a51358c6047808e2bebf423781f28.pdf#page=14) and the [original field cards and photo in Appendix 5](https://a100.gov.bc.ca/pub/acat/documents/r7460/FishHabitatInventoryofSwiftRvrWatershed1995-CA964_1153506896825_373a51358c6047808e2bebf423781f28.pdf#page=19) are the primary sources. The numerical transcription covers PDF pages 2–3, 19–21 and 91–92 of the appendix. Site 5 is the only one whose projection lies between the inlet and outlet. Sites 1 and 23 lie over 7 km and 22 km away, respectively.

On **8 September 1995 at 12:34**, Site 5 recorded the following.

| Field | Recorded value | Interpretation |
|---|---|---|
| Bed material | 30% fines below 2 mm, 20% gravel 2–64 mm, 50% large particles 64–256 mm | Visual estimate. The components sum to 100% despite a `#REF!` by the heading. The bedrock field is blank. |
| Channel and wetted widths | 15 m and 9 m | Ground estimates. The card gives no surveyed length. |
| Average maximum depth | 30 cm in riffles, 80 cm in pools | Ground estimates of local maxima. No mean cross-section depth, stage, bed elevations, discharge or surveyed profile appears on the card. |
| Habitat | 60% riffle, 30% run, 10% pool | The card also reports 3% gradient with method code GE and water temperature 11.5 °C. |
| D90 and compaction | 90 in the cm field, M | The literal 900 mm conflicts with the card's largest size class. Retained as written and excluded from grain-size inference. Compaction is a subjective moderate rating. |
| Boulder cover | 35% of fish cover, with total cover 15% | A fish habitat code that cannot be used as the boulder share of the streambed. |

The DFO and BC [Stream Survey Field Guide, PDF pp. 15 and 33](https://waves-vagues.dfo-mpo.gc.ca/library-bibliotheque/104390.pdf#page=15) defines GE as a ground estimate and explains depth averaging. [Pages 20–22](https://waves-vagues.dfo-mpo.gc.ca/library-bibliotheque/104390.pdf#page=20) describe bed material as channel surface coverage, with broad categories estimated to the nearest 10%. The guide groups boulders with large particles, while this particular card explicitly labels the class 64–256 mm. The sensitivity uses the printed bounds and leaves the discrepancy unresolved.

### Why two locations are retained

The three field sites have distinct fish species combinations. Matching these to the [BC fish observations](https://catalogue.data.gov.bc.ca/dataset/aca81811-4b08-4382-9af7-204e0b9d2448) for waterbody 11215 and this inventory identifies [six records](fiss.csv). Site 5 corresponds to IDs 387139–387141. The database date of 1 May 1996 differs from the field date. These three rows establish an alternative location for a single visit.

| Site 5 location assumption | Station | Offset to line | To Zone 08 | To Zone 18 |
|---|---:|---:|---:|---:|
| Card, WGS84 | 295 m | 13 m | 662 m | 1,739 m |
| Fisheries database, NAD83 UTM 10N | 660 m | 21 m | 351 m | 1,426 m |
| Card, NAD27 check | 403 m | 57 m | 610 m | 1,682 m |

The [field methods](https://a100.gov.bc.ca/pub/acat/documents/r7460/FishHabitatInventoryofSwiftRvrWatershed1995-CA964_1153506872578_373a51358c6047808e2bebf423781f28.pdf#page=8) describe GPS positions and ground estimates. The field card gives `53 03 291`, `121 57 179` without a datum. We read degrees and decimal minutes, giving 53.05485° N, 121.952983° W. Reading the final digits as 29.1 and 17.9 arcseconds would place the point 257 m off the stream line and upstream of the crossing. The alternative projected fisheries coordinates are 569962 E, 5878655 N. The card and photo place the site immediately downstream of a bridge. A road crossing near station 274 m favours the first interpretation. Neither mapped point falls inside the model's 2024 half-width buffer. Using the historical location as an upstream proxy assumes channel continuity despite survey uncertainty, mining and migration. The [placement table](placements.csv) preserves all offsets. The NAD27 check depends on local PROJ datum grids.

## How the inputs differ

The [previous profile](../../bed_profiles.csv) interpolated the logarithm of one inferred median per site. The new profiles interpolate class proportions to each reach centre and pass the full coarse mixture downstream. Within a size bin with bounds `L,U`, cumulative fraction `p` gives `D = L × (U/L)^p`. This log-uniform distribution is an assumption. The resulting medians are proxies. No local sieve or pebble count verifies them.

| Input | Treatment of site evidence | Zone 08 coarse / mineral median (mm) | Zone 18 coarse / mineral median (mm) |
|---|---|---:|---:|
| [Previous profile comparison](comparison.csv) | Interpolated site medians | 75.36 / 37.94 | 90.51 / 32.00 |
| [framework](framework.csv) | Six 2021 sites, assumed 4–64 mm pebbles | 75.55 / 37.96 | 90.51 / 32.00 |
| [alternate](alternate.csv) | Five 2021 sites using geographic coordinates | 75.64 / 38.12 | 90.51 / 32.00 |
| [baseline2](baseline2.csv) | Same six sites, assumed 2–64 mm gravel | 75.55 / 33.33 | 90.51 / 26.91 |
| [site5_card](site5_card.csv) | 2 mm control plus 1995 site at 295 m | 75.55 / 33.33 | 90.51 / 26.91 |
| [site5_fiss](site5_fiss.csv) | 2 mm control plus 1995 site at 660 m | 78.32 / 37.27 | 90.51 / 26.91 |

The table averages the inferred reach medians by actual length overlap. The coarse mixture includes only pebbles and cobbles, with cobbles always 64–256 mm. The mineral mixture includes the finer sediment and excludes organics. The 4 mm case follows the [Wentworth pebble convention](https://pubs.usgs.gov/pp/1230/report.pdf#page=77) with no separate 2–4 mm share. The 2 mm cases assign the 2021 pebble percentage to the full gravel class, combine sand and silt/clay below 2 mm, and normalize mineral shares before blending with 1995. They assume the two survey methods are comparable, which remains unverified.

All tables use metres for diameters. `*_pct` columns give percentages and mixture weights are fractions. Where the 1995 card contributes, the original percentage columns and unavailable sand/silt split are blank. `extended` indicates constant extrapolation beyond the nearest station. In the preferred position, Site 5 affects 27 upstream reaches, including extrapolation to the inlet. The alternative affects 48 centres and contributes 10.15% of the Zone 08 mixture by length. Neither changes Zone 18 sediment directly. Upstream changes can still affect downstream delivery.

## Other records screened

[Coverage](coverage.csv) gives the nearest straight-line distances for each candidate set. The [BC stream inventory](https://catalogue.data.gov.bc.ca/dataset/e616864b-8991-42d1-a2f9-4d4402c32be8) lists eight 1999 sites on this stream. The closest is 2.70 km upstream by straight line. The linked EcoCat 51982 report was inaccessible, so the check uses the public site records only. Across 141 geolocated 2022 samples in [ARIS 40923](https://apps.nrs.gov.bc.ca/pub/aris/Report/40923Z.zip/), neither coordinate representation places a site within 749 m. The [1977 pebble study](https://apps.nrs.gov.bc.ca/pub/aris/Report/06295.pdf/) concerns Wingdam Creek and gullies, separate from the modelled mainstem.

The nearest [regional geochemistry point](https://catalogue.data.gov.bc.ca/dataset/regional-geochemical-survey-data), 93H841154, is 73 m from the line and 486 m from Zone 08. The [BC metadata workbook](https://catalogue.data.gov.bc.ca/dataset/49a73c36-4a25-4be5-b6d1-abd020fb031a/resource/cda9ab00-dc20-4b7d-95ea-5e4f54abf369/download/rgs2020_metadata.xlsx) (litho rows 18–21, 32–33 and 38) specifies NAD83 and decodes the 0.6 m bank-to-bank width and composition code 130, indicating minor sand, major fines and no organics. Depth units vary by survey. We excluded this off-channel record.

We screened 4,329 Pacific [CABIN](https://cabin-rcba.ec.gc.ca/Cabin/opendata/cabin_study_data_mda08_1987-present.csv) visits after dropping six entries with zero longitude, plus 95 UTM zone 10 points in five fisheries workbooks. None falls inside the model corridor. The [1998 habitat overview, p. 47](https://a100.gov.bc.ca/pub/acat/documents/r52364/27_Report_1491939233553_1938570822.pdf#page=57) reuses the 1995 inventory. The [DFO summary, pp. 44–45](https://waves-vagues.dfo-mpo.gc.ca/Library/40601468.pdf#page=44) and [watershed assessment, §6.6.3](https://a100.gov.bc.ca/pub/acat/documents/r8563/Cottonwood_Level1WSAssessment_1267052765043_69ab82cdc0343fb75856065c614e368e33b7c00508c6fef1ce94f9eb9bfc77d0.pdf#page=39) document past mining and sediment disturbance. They provide no verified contemporary grading at either zone.

## Reproduce

From the repository root, use the study environment with NumPy, pandas, Shapely, pyproj and Matplotlib. These commands regenerate the profiles and figure offline from the included tables.

```bash
D=studies/wingdam/survey_update/gravel
python "$D/prepare.py"
python "$D/cards.py"
python "$D/figure.py"
```

The optional source audit also requires openpyxl, [the original ARIS archive](../../sources.json) under `studies/wingdam/raw/` and [the supplemental data files](sources.json). The download flag retrieves missing tabular and spatial sources (about 28 MB) into `studies/wingdam/tmp/new_gravel/`. Omit it to reuse the cache. Include `--reports` to verify the PDF sources too (about 204 MB more). The 1995 cards were read manually from scans. Review the cited pages against [cards.csv](cards.csv) to audit their transcription.

```bash
python "$D/prepare.py" --read-workbook
python "$D/screen.py" --download
python "$D/cards.py" --fiss studies/wingdam/tmp/new_gravel/fiss_points.json
```

The audit checks SHA-256 hashes, allowing time and ordering changes in WFS responses when geometries and properties still agree. It reads workbook values without executing macros. BC warehouse data contain information licensed under the [Open Government Licence – British Columbia](https://www2.gov.bc.ca/gov/content/data/open-data/open-government-licence-bc). CABIN is provided by Environment and Climate Change Canada. Source reports remain with their publishers. Consult ARIS and EcoCat terms before redistributing extracts.
