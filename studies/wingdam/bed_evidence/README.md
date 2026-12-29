# What is known about the modern creek bed?

**Six field sites on the modelled corridor record no exposed bedrock.** The sites include five longitudinal bars and one vegetation trap, sampled in June–July 2021. All report cobbles and pebbles. These point observations support a covered-bed experiment. None determines whether rock is exposed between sites, across the rest of the channel, or during scour. No source reviewed establishes the local burial depth, grain entrainment threshold, fracture geometry or duration of trapping.

## Direct evidence from stream sampling

Jacob Van Breugel and Stephen Kocsis, [ARIS 40787](https://apps.nrs.gov.bc.ca/pub/aris/Detail/40787), dated 28 October 2022 and catalogued in 2023, describe the campaign on [printed pp. 24–25, §6.1.1 and Fig. 6.1](https://apps.nrs.gov.bc.ca/pub/aris/Report/40787.pdf/#page=35). [channel_samples.csv](channel_samples.csv) uses the [digital attachment](https://apps.nrs.gov.bc.ca/pub/aris/Report/40787Z.zip/), `Spreadsheets/Stream Samples Assay Complete 2021.xlsx`, sheet `survey_0`, Excel rows 54 and 99–103. It excludes assays and pan results. All six sites carry a possible-contamination flag. Sampling locations selected for sediment collection may overrepresent depositional settings.

| Sample | Date in 2021 | Reach | Station (m) | Offset (m) | Cobbles / pebbles / sand (%) | Boulders |
|---|---|---:|---:|---:|---|---|
| 48298 | 24 Jun | 26 | 400.2 | 1.2 | 30 / 30 / 20 | Few |
| 59503 | 20 Jul | 75 | 1,125.0 | 1.7 | 40 / 30 / 10 | Many |
| 59504 | 20 Jul | 99 | 1,483.8 | 3.5 | 40 / 20 / 20 | Many |
| 59505 | 20 Jul | 138 | 2,064.1 | 5.0 | 40 / 20 / 20 | Many |
| 59506 | 21 Jul | 152 | 2,282.9 | 4.7 | 40 / 20 / 20 | Many |
| 59507 | 21 Jul | 177 | 2,645.3 | 4.4 | 40 / 20 / 20 | Few |

Each row also records 10% silt and clay combined, and 10% organics. The five percentage fields sum to 100%. Boulders have a separate qualitative field. Their fractional coverage is unknown. The workbook and methods section do not define the percentages by mass, volume or mapped area. The authors describe a 3 mm sieve for lab sample preparation. Cobbles and pebbles cannot be a size analysis of that screened material. Treat the percentages as site descriptions. No measured D50 follows from them. If a model assigns pebble diameters of 4–64 mm and cobbles of 64–256 mm, those bounds come from the [Wentworth scale, USGS Table 4](https://pubs.usgs.gov/pp/1230/report.pdf#page=77). The field team's class boundaries and handling of granules (2–4 mm) are unspecified.

**Coordinates and selection.** The report cover (PDF p. 3) gives NAD83 / UTM 10N. Section 6.1.1 identifies Table 11.1 as the UTM 10N location table. We apply that frame (EPSG:26910) to the spreadsheet's East and North columns. This choice follows the report's convention. As a cross-check, all 24 East/North pairs in its companion bulk till spreadsheet match printed Table 6.1 (p. 37). We did not independently transcribe the stream appendix. Of all 173 stream rows, six points fall within the model half-width buffers. All six have stream class Primary. Their nearest [atlas lines](../derived/fwa.json) belong to Lightning Creek, blue line key 356362152, with offsets of 1.1–14.0 m. The nearest explicit exposure, secondary-stream sample 48210, is 224 m from the model line. Secondary-stream sample 48902 is 37 m away and outside the buffer.

The sheet also has geographic x and y. Treating this pair as WGS84 produces positions differing by 0.01–9.38 m from the transformed UTM values. Five of six still fall in the buffer. Site 59506 shifts to 13.9 m from the line. The survey predates the 2024 model terrain. Treat all reach assignments as approximate. No point was moved to force agreement.

**Field mapping.** [channel_samples.py](channel_samples.py) defines the complete source-to-CSV mapping in `FIELDS`. Sample Number becomes `sample_id`. East, North and geographic x, y remain under `east_raw`, `north_raw`, `longitude_raw`, `latitude_raw`. Projected `x,y` are in EPSG:3157 metres. Station runs downstream from the inlet. Distances and the alternate location check use metres. `stream_width_raw` preserves the unitless header and has no role in computing the channel envelope. The five `*_pct` values remain in percent. Divide by 100 for dimensionless fractions. No renormalization has been applied.

## Mainstem measurements upstream

Triton Environmental Consultants surveyed two riffle–pool sites on Lightning Creek in August 1999. [BC Stream Inventory Sample Sites](https://catalogue.data.gov.bc.ca/dataset/e616864b-8991-42d1-a2f9-4d4402c32be8) records them under project 53, waterbody 11215. The table uses straight-line distances from the mapped sites to the model inlet. Channel distances would be longer.

| Site ID | Date | Distance | Survey length | Dominant / secondary | D95 | Largest movable | Channel / wetted width |
|---|---|---:|---:|---|---:|---:|---:|
| 58615 | 19 Aug 1999 | 2.70 km | 200 m | Cobble / gravel | 65 cm | 20 cm | 18.53 / 13.27 m |
| 58617 | 26 Aug 1999 | 9.87 km | 170 m | Gravel / cobble | 30 cm | 16 cm | 16.92 / 8.92 m |

The [BC catalogue field definitions](https://catalogue.data.gov.bc.ca/api/3/action/package_show?id=e616864b-8991-42d1-a2f9-4d4402c32be8) specify **centimetres** for both `DOMINANT_SIZE` (D95) and `LARGEST_MOVEABLE_PARTICLE_SIZE`. [surveys.csv](surveys.csv) retains both raw fields and adds conversions to metres. Width, pool depth and surveyed length use metres, gradient uses percent. BC Fisheries' [2001 manual, §§4.2.6.1–3, pp. 4:12–13](https://www2.gov.bc.ca/assets/gov/environment/natural-resource-stewardship/nr-laws-policy/risc/recce2c.pdf) describes a visual dominant class (gravel 2–64 mm, cobble 64–256 mm), a selected intermediate-axis measurement for D95 and field signs of mobility for the largest movable clast. This manual postdates the surveys. Neither field supplies a median size, full grading curve, measured entrainment stress or contemporary local calibration.

[Freshwater Atlas](https://openmaps.gov.bc.ca/geo/pub/wfs?service=WFS&version=1.0.0&request=GetFeature&typeName=pub:WHSE_BASEMAPPING.FWA_STREAM_NETWORKS_SP&srsName=EPSG:26910&bbox=569500,5878800,580500,5882000,EPSG:26910&outputFormat=application/json&maxFeatures=3000) segments 700870606 and 700870149 lie 12.7 and 2.4 m from the inventory points. Both share Lightning Creek blue line key 356362152 with inlet segment 700871307. The warehouse lists BC Albers (EPSG:3005) for inventory sites. We transformed the WFS longitude/latitude (EPSG:4326) and atlas data (EPSG:26910) into NAD83(CSRS) / UTM zone 10N (EPSG:3157). The projected CSV coordinates retain computational precision. Neither site records field UTM positions or survey accuracy.

## Local cover and bedrock

- [Millonig, Maciag and Buchanan, 15 January 2015, ARIS 35071](https://apps.nrs.gov.bc.ca/pub/aris/Report/35071.pdf/) describes intermittent exposures along the creek without assigning them to a wetted bed, bank or model station (PDF p. 15). The authors compare the gravel bed to 4 m of Holocene sands, pebbles and cobbles at the drill fence (Table 4 and discussion, PDF pp. 43, 45–46). Their nearby outcrop reference points towards the highway. The 2014 road-based fence lies 41–69 m from the model line. Table 3 (PDF p. 36, WGS84 / UTM 10N per cover) gives interpreted contacts at 87.5 and 68 m. The authors question rock identification from cuttings. No contact is assigned to RC01.
- [Downie, 12 July 2016, ARIS 36142](https://apps.nrs.gov.bc.ca/pub/aris/Report/36142.pdf/), Tables 7–8 (PDF pp. 25–26), documents 2010 sonic hole CVG-10-10, NAD83 / UTM 10N, 46.8 m from the line. The upper 4.57 m comprises sand and gravel. At 2.44–4.57 m the log describes roughly 3 mm granules and clasts up to 80 mm. Weathered schist begins at 49.07 m, then gravel recurs. These are valley-fill observations. The Deep Lead paleochannel beneath this valley cannot serve as a modern surface trap.
- [ARIS 32764, 2011 underground program](https://apps.nrs.gov.bc.ca/pub/aris/Report/32764.pdf/), Table 3 (PDF p. 23, mine-grid UTM interpreted as NAD83 zone 10N), places WUG11-05 underground. [ARIS 42607, 2023 field stations](https://apps.nrs.gov.bc.ca/pub/aris/Report/42607Z.zip/), `WD2023_geostations.xlsx` (NAD83 zone 10N), places the closest of the ten in-window stations at a road outcrop 473 m away.

[distances.csv](distances.csv) screens the mapped points against the [network](../derived/network.csv) and the union of its segments buffered by half their individual estimated widths, including round end caps. None intersects. Station is the nearest projection and does not imply material continuity across the offset. The model envelope approximates a channel, with unknown survey, mapping and channel migration errors. No regional lithologic polygon, fault crossing or magnetic anomaly establishes surface exposure.

## Independent coverage checks

- [workbooks.csv](workbooks.csv) screens 16 sheets from the four study archives and the small [ARIS 40923 attachment](https://apps.nrs.gov.bc.ca/pub/aris/Report/40923Z.zip/). The 2022 stream sheet's nearest UTM point is 750 m away. The 2021 bulk till sheet's nearest is 487 m away. The two intersecting 2020 rock records at one location (SK061–062) describe loose float, not in-place rock. Seven intersecting soil records describe terrestrial samples including banks and floodplain. A buffer intersection alone is insufficient to classify an observation as streambed material. No exposed channel rock is established. This secondary screen assumes NAD83 / UTM 10N for numeric easting–northing pairs. Blank counts indicate sheets without those fields. ARIS 42501 contains UAV magnetic data, not a site workbook.
- [coverage.csv](coverage.csv) lists 23 BC feature queries for E 568700–570390, N 5876850–5879350 in EPSG:26910. The four provincial stream-crossing layers, forest bridges and fish obstacles returned zero records. Three fish observations share a point 21 m from the model line and lack substrate measurements. The overlapping TRIM [water point](https://delivery.maps.gov.bc.ca/arcgis/rest/services/whse/bcgw_pub_whse_basemapping/MapServer/36) is a flow arrow. [Water lines](https://delivery.maps.gov.bc.ca/arcgis/rest/services/whse/bcgw_pub_whse_basemapping/MapServer/100) denote streams, banks and swamp. Land-cover lines supply no explicit streambed observations.
- [Terrain intersections](terrain_intersections.csv) show 2,578 m in glaciofluvial polygons and 303 m in till on the 1:50,000 FRBC 31 map. At 1:20,000 the terrain projects give different mixtures, including fluvial units. These are generalized landforms. Overlapping map projects must not be summed. None resolves channel exposure.
- [BCGS GeoFile 2021-13](https://cmscontent.nrs.gov.bc.ca/geoscience/PublicationCatalogue/GeoFile/BCGS_GF2021-13.pdf) records 57 surface and 23 subsurface points and zero area features within the wider NAD83 box (−122.10, 53.00, −121.80, 53.10). The nearest surface point lies 1,783 m away. Some compiled depths disagree with ARIS 35071, and a zero depth at an underground collar does not establish exposure at ground level.
- The [Cottonwood fish-habitat overview, Table 6](https://www.env.gov.bc.ca/cariboo/env_stewardship/wrp/reports/combined/cottonwood/cottonwood_overview/cottonwood_overview_final.html) gives reach-scale substrate context. The [subsequent riparian report](https://www.env.gov.bc.ca/cariboo/env_stewardship/wrp/reports/combined/cottonwood/cottonwood_rapp/cottonwood_level1_rapp/cottonwood_level1_rapp_final.html) identifies gaps on Lightning Creek. The photographs in the [2025 Beaver Pass design report, §4](https://www2.gov.bc.ca/assets/gov/driving-and-transportation/transportation-infrastructure/contracting-with-the-province/documents/26201-0000/sch_t3_-_1_-_beaver_pass_-_hydrotechnical_design_report.pdf) concern a different crossing upstream. No exposure was assigned from them.

## Reproduction

Use the study environment with Shapely 2.1+, GeoPandas, pyogrio, openpyxl and curl. The supplied CSVs can be used offline. To regenerate the checks from the study's [raw cache](../sources.json), run these commands from the repository root. The downloaded supplemental files and regenerated tables go under `studies/wingdam/tmp/evidence/`. Omit `--download` to reuse cached responses.

```bash
D=studies/wingdam/bed_evidence
python "$D/channel_samples.py"
python "$D/inspect_workbooks.py" --download
python "$D/extract.py" --download
python "$D/audit_channel.py" --download
```

The [survey manifest](sources.json) and [coverage table](coverage.csv) include 28 December 2026 UTC snapshot URLs and SHA-256 hashes. Dynamic response timestamps change across downloads. The GeoFile reader may warn about dropping measure coordinates. Intersections use XY only. BC atlas and inventory data contain information licensed under the [Open Government Licence – British Columbia](https://www2.gov.bc.ca/gov/content?id=A519A56BC2BF44E4A008B33FCF527F61). ARIS records are author submissions. Check the source terms before redistributing extracts.
