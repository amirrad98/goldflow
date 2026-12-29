# What do the fracture surveys tell us?

**No record reviewed establishes an open fracture on the present bed in either zone.** The nearest measured fracture orientations in the rock workbooks lie more than 650 m away. One stream sample in Zone 08 reports no exposed bedrock. Zone 18 has no comparable observation inside its boundaries. Leave surveyed rock traps unassigned in both zones. Exposure during floods remains unknown.

![Field sites, distances to the two channel segments, and two measured strikes at the nearest fracture station](Rock.png)

[Zone measurements](zone_evidence.csv) · [Map layers in WGS84](evidence.geojson) · [Sources, licences and file hashes](sources.json)

## What was measured

| Observation | Zone 08 | Zone 18 |
|---|---:|---:|
| Distance downstream from model inlet | 1,008.4–1,152.5 m | 2,449.1–2,593.1 m |
| Closest fracture station, RMK21-18 | 655.4 m | 726.3 m |
| Closest drill collar in ARIS 39999 | WD20-04, 162.3 m | WD21-20 and 21, 123.6 m |
| Closest modern Lightning Creek sample | 59503, 1.7 m | 59507, 49.2 m |

Offsets are the shortest horizontal distances to the zone’s centreline segment. Sample 59507 projects 52.2 m downstream of Zone 18. The [six 2021 stream samples](../../bed_evidence/README.md) record no exposed rock at the collection points. Sampling favoured depositional settings. None measures groundwater, cover thickness or maximum scour.

**Surface structures.** [ARIS 39999](https://apps.nrs.gov.bc.ca/pub/aris/Detail/39999) and [40787](https://apps.nrs.gov.bc.ca/pub/aris/Detail/40787) yield [33 fractures and 11 joints](structure_readings.csv) at 41 distinct coordinate pairs. The 2020 rock workbook labels the angle as azimuth. The 2021 sheet uses strike. The diagram displays the latter clockwise from north as filed, with no magnetic correction or inferred dip direction. In `Rock Assay Complete 2021.xlsx`, sheet `survey_0`, rows 117–118 give 295°/45° and 84°/36° at RMK21-18. [Samples 48136 and 48137](https://apps.nrs.gov.bc.ca/pub/aris/Report/40787.pdf/#page=820) confirm E 569050, N 5878290. The exposure field is blank. Neither the orientations nor clay and mica seams establish a clear opening.

**Drilling.** The [21 collar records](drill_casing.csv) use the individual logs. [WD20-04](https://apps.nrs.gov.bc.ca/pub/aris/Report/39999.pdf/#page=374) dips −85° from horizontal. Its casing extends 64.01 m and its first logged rock includes pyrite on fractures. [WD21-20](https://apps.nrs.gov.bc.ca/pub/aris/Report/39999.pdf/#page=291) and [WD21-21](https://apps.nrs.gov.bc.ca/pub/aris/Report/39999.pdf/#page=299) dip −53.5°. Casing extends 12.90 and 21.34 m respectively. Their shared collar differs by 14.3 m from the [summary coordinates](https://apps.nrs.gov.bc.ca/pub/aris/Report/39999.pdf/#page=159). WD21-21 records moderate fracturing at 30.17–35.75 m and strong fracturing at 40.36–40.77 m. These are distances along the drill hole. The [18 selected fracture intervals](fracture_intervals.csv) retain the original trace, weak, moderate and strong codes from five log pages. They cannot determine vertical depth beneath the stream.

## Checks for closer evidence

- [Site checks](site_checks.csv) distinguish rock structure from exposure. Soil records with bedrock parent material lie 55.0 m and 51.1 m from Zones 08 and 18. Another such record, 37968, falls inside the simulated wet area between zones. Soil provenance supplies no opening dimensions. Sample 59607 near Zone 18 describes clay at a fault in a mine decline. The nearest positive stream exposure in 2021, 48210, is on a secondary stream 224.1 m from the route.
- [ARIS 40923](https://apps.nrs.gov.bc.ca/pub/aris/Detail/40923) adds foliation observations. [ARIS 42607](https://apps.nrs.gov.bc.ca/pub/aris/Detail/42607) describes fracture staining on a loose fragment, MGWDR002. Neither establishes local fracture orientations on the bed. Earlier reports record [variable exposure near Pinegrove Creek](https://apps.nrs.gov.bc.ca/pub/aris/Report/06238.pdf/#page=5) and [outcrop along canyon and tributary sections](https://apps.nrs.gov.bc.ca/pub/aris/Report/18558.pdf/#page=16). These descriptions lack locations precise enough to assign a wet cell.
- [ARIS 32493](https://apps.nrs.gov.bc.ca/pub/aris/Report/32493.pdf/#page=18) describes schist at the 60 m mark along a resistivity profile. [Electrode 13](https://apps.nrs.gov.bc.ca/pub/aris/Report/32493.pdf/#page=26) there is approximately 539 m from Zone 08 and 1,047 m from Zone 18 (WGS84 UTM 10N, E 569273, N 5878585, reported GPS accuracy 5 m). This is an upland outcrop.
- [ARIS 42501](https://apps.nrs.gov.bc.ca/pub/aris/Report/42501.pdf/#page=29) concerns an older channel about 51 m below the valley floor. Its [gouges and fractures up to 15 cm wide](https://apps.nrs.gov.bc.ca/pub/aris/Report/42501.pdf/#page=30) include clay fill. Using 15 cm as a clear opening on today’s bed would conflate two environments.
- [BC bedrock mapping](https://catalogue.data.gov.bc.ca/dataset/ef8476ed-b02d-4f5c-b778-0d44c9126144) places Zone 08 over dioritic rocks and Zone 18 over Snowshoe Group metamorphic rocks. [Regional thrust 41310](https://catalogue.data.gov.bc.ca/dataset/c94e0c13-5385-49c1-9922-822e10135fc6) intersects the model line about 4 m upstream of Zone 18. The underlying maps span 1:50,000–1:250,000. That small offset has no field precision. It identifies a reach to inspect for exposed rock, aperture, free depth, infill and sediment cover.

## Reproduce the checks

The [ARIS index query](sources.json) returned 155 report locations across a 20 km square. The review targeted nearby reports with geological, drilling and stream evidence. Index points can be far from field sites. [ARIS 43331](https://apps.nrs.gov.bc.ca/pub/aris/Detail/43331) was pending review. The inventory is incomplete.

Distances use NAD83 UTM 10N (EPSG:26910) transformed to [the study grid](../../sources.json) (EPSG:3157). The alternative WGS84 position for RMK21-18 differs by 6.8 m. Two other 2021 locations differ by over 400 m. Repeating with alternate positions retains the nearest station. The map exports points within 1 km of either segment, the segments and the thrust.

The baseline 1939 simulation places all six stream sites in connected wet cells at all 29 modelled discharges. This tests spatial overlap only. Across the baseline, coarse, fine, cut and 1938 control grids, the nearest fracture or joint is 470.7–474.1 m from connected water. All 21 collars fall outside connected water. Cell −1 means no overlap at any tested discharge. Even including dry land, the nearest orientation lies 404.5 m outside the full 45,018-cell grid shared by the baseline and revised terrain runs.

Run from the project root with the original flood archive available. The figure also needs GoldFlow’s `report` extra.

```bash
python studies/wingdam/survey_update/rock/screen.py
python studies/wingdam/survey_update/rock/figure.py
```

For the raw check install `openpyxl` and Poppler’s `pdftotext`, then pass `--archive DIRECTORY` to `screen.py` with the five files named under `inputs` in [sources.json](sources.json). It checks SHA-256 before extraction. Original reports remain with their publishers. To test another mesh, use `--cells path/to/cells.npz --output path/to/check`. Omitting `--output` verifies the archived tables.
