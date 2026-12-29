# Lightning Creek water and cross-section evidence

The search found **one seismic section crossing Zone 18, two historical drawings near the target reaches, and no verified modern underwater bed survey in either zone**. The 2015 section supports a local comparison with the thickness of cover above deep rock. The historical drawings support a sensitivity test for channel shape. No stage, water depth or bed elevations have been assigned to the current creek from those sources.

All positions are in metres in NAD83(CSRS) UTM 10N (EPSG:3157). Station increases downstream along [the model route](../../derived/network.csv). A zone is one of 20 equal lengths of that line. Offsets and distances to zones are shortest horizontal distances. The station of a distant point is its nearest projection, with no assumption of hydraulic connection. Extra decimal places allow checking calculations.

## October–November 1959 seismic traverse near Zone 08

[Velocity Surveys Ltd., ARIS 00292, p. 8](https://apps.nrs.gov.bc.ca/pub/aris/Report/00292.pdf/#page=8) reports two **minimum** thickness estimates of glacial and other cover above rock. V3 gives 148 ft (45.11 m) and V2 gives 205 ft (62.48 m). Weak arrivals and no clear high-velocity transition led to an assumed arrival break. The authors mark the resulting rock elevations as maxima. [Pages 4–7](https://apps.nrs.gov.bc.ca/pub/aris/Report/00292.pdf/#page=4) describe terrace profiles, benchmark ties and a lack of reverse shots. Local shot-hole water cover is unrelated to stream depth.

The [plan on p. 19](https://apps.nrs.gov.bc.ca/pub/aris/Report/00292.pdf/#page=19) spans 9 October to 4 November. To position the arrows, we anchored Melvin shaft to ARIS 36142 p. 27, scaled the scanned plan by its 5,280 ft bar and rotated the true north arrow to grid north using local meridian convergence. V3 and V2 project to stations 1,098 and 1,161 m, respectively, about 20 and 21 m from Zone 08. The second shaft differs by 32 m from the old plan's estimated No. 2 shaft, identified with Sanderson in [the 1941 caption, p. 72](https://propertyfile.gov.bc.ca/reports/PF014812.pdf#page=72).

[Eight rows](drift1959.csv) represent just two values. Each also has a two-shaft registration check and an alternate position based on distance along the bent spread using the text's approximate 300 and 500 ft offsets. The combinations put V3 between 0.4 and 55.5 m from Zone 08 and V2 between 14.3 and 21.1 m. These ranges describe map sensitivity only. Use these thicknesses as nearby historical context. They cannot resolve the rock contact under a stream cell.

## April 2015 seismic profile in Zone 18

Frontier Geosciences surveyed 8–14 April 2015. [ARIS 36142, pp. 51–53](https://apps.nrs.gov.bc.ca/pub/aris/Report/36142.pdf/#page=51) describes relative elevations by chain and inclinometer, absolute elevations from the operator's mapping and survey, and seismic refraction interpretation by the method of differences. The vertical datum, creek stage and geophone immersion are unspecified.

- [The plan on p. 60](https://apps.nrs.gov.bc.ca/pub/aris/Report/36142.pdf/#page=60) gives SL15-5 and two mapped creek edges at 1:2,500. The 50 m marginal ticks fit the linear conversion within 0.05 m on paper converted to ground units. We assume NAD83 UTM 10N per [the companion map on p. 27](https://apps.nrs.gov.bc.ca/pub/aris/Report/36142.pdf/#page=27). Real alignment and edge errors are unknown.
- [The 1:500 profile on p. 65](https://apps.nrs.gov.bc.ca/pub/aris/Report/36142.pdf/#page=65) gives a ground line, first refractor and interpreted deep rock. The vector traces run SSW to NNE. We matched ends by fractional distance along the profile and plan (225.26 and 225.29 m). [Crossing samples](seismic_crossing.csv) interpolate the plotted curves at receivers, vertices, mapped boundaries and the present model route. Receivers 19 and 20 are about 9.8 m apart. Intermediate vertices do not increase survey resolution.
- The crossing is 186.32 m along SL15-5, at **station 2,585.76 m**. The drawing gives surface 926.77 m and deep rock 891.15 m, a difference of **35.62 m**. Across the mapped edges, 13.91 m apart on this oblique line, plotted cover ranges from 35.34 to 37.53 m. The first interface is only about 0.27 m below the drawn surface at the crossing. [The interpretation on p. 56](https://apps.nrs.gov.bc.ca/pub/aris/Report/36142.pdf/#page=56) allows several loose surface materials over mixed saturated sediments. Velocity boundaries can miss thin layers and can have multiple geological explanations. They establish neither loose bed thickness nor fracture openness.
- [Mapped spans](seismic_spans.csv) repeat the [optical transects](../rock/technical.csv) 7–12 in Zone 18. These range from 4.59 to 12.16 m, with additional samples shifted 4 m in either direction along the local tangent. The two most downstream spans are 10.94 and 12.16 m. The vintage and stage of the mapped edges are unknown. Differences from the optical spans cannot establish erosion or changes in discharge.

### Does the profile distinguish the two model surfaces?

The [relative relief check](seismic_relief.csv) cancels any constant datum offset by subtracting each surface from a straight line between its own endpoints. One comparison uses the outer receivers 18 and 21, 29.31 m apart. Another uses the plotted creek edges, 13.91 m apart. We sampled the 1 m terrain raster by bilinear interpolation and used each intersected triangle's mean elevation in the model. The latter can jump at cell boundaries.

| Profile | Below outer line at 19 | Below outer line at 20 | Mean below edge line | RMS difference from drawn shape between edges |
| --- | ---: | ---: | ---: | ---: |
| 2015 drawing | 1.29 m | 1.26 m | 0.235 m | — |
| Straight segments joining 2015 receivers | 1.29 m | 1.26 m | 0.218 m | 0.056 m |
| Terrain raster | 0.77 m | 0.73 m | 0.112 m | 0.146 m |
| Area-averaged mesh | 0.17 m | 0.71 m | 0.255 m | 0.108 m |
| Additional relief scenario | 0.17 m | 0.95 m | 0.301 m | 0.109 m |

The added relief narrows the difference at receiver 20, but it barely changes the shape error between the edges. Shifting the comparison by 1 m east, west, north or south changes which scenario fits better. The table also includes 2 m shifts. They are sensitivity checks, with no fitted offset or inferred survey accuracy. Increasing integration density eightfold changes all metrics by under 0.001 m. This tests numerical convergence only. The profile cannot resolve a preferred correction to the submerged bed.

## February 1938 cross sections

[Section I on p. 88](https://propertyfile.gov.bc.ca/reports/PF014812.pdf#page=88) and [section G on p. 95](https://propertyfile.gov.bc.ca/reports/PF014812.pdf#page=95) in the Nixon archive include a blue creek symbol with a black lower outline. The sheets are dated 3 February 1938 and use older boreholes. They lack a measured water-level time, flow and stated vertical datum. [PF014838](https://propertyfile.gov.bc.ca/reports/PF014838.pdf), dated 15 February 1938, supplies the crossing directions and the section labels.

| Section | Approximate station | Drawn vertical extent | Projected span | Drawn bed to rock | Material at stream |
| --- | ---: | ---: | ---: | ---: | --- |
| I | 2,551 m, Zone 18 | 1.50 m | 10.42 m | 31.08 m | Boulder clay over gravel and clay |
| G | 934 m, about 75 m upstream of Zone 08 | 2.48 m | 12.53 m | 28.90 m | Clay at a boulder-clay margin, sand and gravel deeper |

[Manual picks](historical_picks.csv) use native 200 dpi images. The 100 ft grid spans 200 pixels horizontally and 203 vertically. We measured top-line intersections with the outline, then sampled the centre of the bottom stroke. Faded colour alone gives a smaller span. Multiply the span along the section by the absolute sine of the angle between the section and the local creek to project across the stream. Longer plan secants change I to 11.80 m and G to 12.42 m. The plan's band width differs from the section's outline. Neither defines bankfull width.

[Section results](historical_sections.csv) allow 3 pixels per water or bed pick, giving ±0.90 m for paired vertical readings. A 5-pixel rock pick and 3-pixel bed pick give ±1.20 m. These are reading sensitivities only. Field, drawing and interpretation errors are unknown. Rock is inferred between holes, with a dashed contact at G. The reported 921.31 and 942.48 m waterline heights use the original local grid. Do not difference those heights against newer datasets.

**Location checks.** [Five workings marks](historical_location_check.csv) match the Melvin shaft and junctions and ends of two crosscuts between PF014838 and ARIS 36142 p. 27. This similarity fit uses no creek points or 2016 data. Its RMS residual is 3.15 m. I and G fall at 2,552.39 and 933.89 m, with lateral offsets 3.28 and 18.99 m. An alternate check uses the shaft only, the 1:3,600 scale and a 3000S line assumed parallel to grid east. Rotating that line by ±2° tests sensitivity. G lies well beyond the controls. These are approximate matches and both maps may reuse older source material.

[The original eight borehole matches](historical_controls.csv) used [a March 2016 compilation, Fig. 3](https://cdn-ceo-ca.s3.amazonaws.com/1hinbsc-1epmr3b-OMM-Omineca-First43101.pdf#page=22), solely as a locator. **This report is superseded.** The issuer [removed it and retracted financial, forecast and capital cost disclosures](https://www.accessnewswire.com/newsroom/en/omineca-announces-retraction-of-technical-report-and-associated-news-releases-517493), citing noncompliance with NI 43-101. We could not verify the drawing against [the July replacement filing](https://www.accessnewswire.com/518549/omineca-announces-filing-of-updated-technical-report-for-the-wingdam-property). The original fit has RMS residual 2.78 m and two shaft checks differing by 1.85 and 11.48 m. The independent fit changes longitudinal placement by under 1.5 m. All profile and width picks come directly from 1938 material.

[The 1941 field account, p. 7](https://propertyfile.gov.bc.ca/reports/PF014812.pdf#page=7) estimates about 4.6–5.5 m width, 0.3 m depth and at most 2.83 m³/s near 1 August. [The P-65 bridge caption, p. 74](https://propertyfile.gov.bc.ca/reports/PF014812.pdf#page=74) estimates 9.1 m width, mostly less than 0.3 m depth and drift marks up to about 0.9–1.2 m above that level. The locations and dates cannot be matched to either drawing.

## Possible sealing of the bed

In the drainage account on [PDF p. 7, printed p. 5](https://propertyfile.gov.bc.ca/reports/PF014812.pdf#page=7), Earl K. Nixon described what he thought was silt sealing and low seepage under ordinary flow. The field visit was 27 July – 2 August 1941. [Crowhurst’s 23 April 1974 report](https://propertyfile.gov.bc.ca/showDocument.aspx?docno=860540) acknowledges Nixon on PDF p. 3, guesses the source date as around 1942 and reproduces the drainage account on [PDF pp. 17–18](https://propertyfile.gov.bc.ca/reports/PF860540.pdf#page=17). The dated original takes priority. A repeated quotation does not supply a second observation. Both scans were compared visually.

Neither source supplies present-day permeability, thickness or continuity of a seal, gravel pore sizes, a measurement during the gauge windows or a known station within either zone. The [access sensitivity test](../access.py) bounds the impact of limiting particle entry separately from the mixed grain size tests. It does not convert water leakage into a particle capture probability.

| Retrieved BC Property File | SHA-256 of the PDF |
|---|---|
| PF014812 | `40210167e93337ea653830a95416f8bd7803370b666f4e7246570f9ed4eb2203` |
| PF860540 | `c1aa52b08af330a5db69e4f358b6fbd739c17c1d3cfba1f44b50ca648c81a576` |

## Satellite screening

A [NASA CMR ATL03 v007 search](https://cmr.earthdata.nasa.gov/search/granules.json?short_name=ATL03&version=007&bounding_box=-121.976,53.04,-121.951,53.057&page_size=400) identified [55 day and track pairs](satellite.csv) from November 2018 through September 2026. [OpenAltimetry](https://openaltimetry.earthdatacloud.nasa.gov/data/openapi/v3/api-docs) returned 254,207 photons from 34 pairs across six beams. Its responses do not specify the processing version. Medium or high confidence identifies signal only. There were [168 such photons](nearby_photons.csv) within 25 m of Zone 18. The closest to Zone 08 was 41.8 m away.

[Two groups](satellite_screening.csv) were within 5 m of the route. Median approximate heights were 927.20 m at station 2,570 m on 16 December 2018 and 928.27 m at 2,440 m on 24 October 2023. These use [ellipsoidal heights](https://nsidc.org/sites/default/files/documents/technical-reference/icesat2_atl03_atbd_v007.pdf#page=116) minus [CGG2013i08 geoid separation](https://cdn.proj.org/ca_nrc_CGG2013i08.tif), ignoring frame and epoch corrections. Terrain differences are illustrative. Ice, snow, banks, foliage and underwater refraction remain unresolved. [ATL13 inland water](https://nsidc.org/data/atl13/versions/7) returned empty series for 13 requests, including every day with photons within 100 m of either zone. [ATL24 coastal bathymetry](https://nsidc.org/data/atl24/versions/3) returned empty series for the two closest passes. No classified bottom or stage was established.

## Provincial observations

[Coverage](coverage.csv) records 23 BC OpenMaps queries, including stream inventories, crossings, water stations and lake bathymetry. Proximity alone cannot establish a common waterbody. Each response count was checked for truncation. Provincial [EnMoDS](https://catalogue.data.gov.bc.ca/dataset/83a585fe-effb-48bd-8a03-d35db4eeb1bb) and [stream inventory](https://catalogue.data.gov.bc.ca/dataset/e616864b-8991-42d1-a2f9-4d4402c32be8) data are provided by the Province of British Columbia under the [Open Government Licence – BC](https://www2.gov.bc.ca/gov/content?id=A519A56BC2BF44E4A008B33FCF527F61).

- [Six local stations](locations.csv) include two outfalls and an inactive station with no results. E207587 is 53.55 m from Zone 18. [Suspended material](suspended.csv) fell from 359 mg/L on 10 May 1989 to 18 mg/L on 21 June. These preliminary ungraded samples lack matched flow and do not describe bed gravel.
- [Two spring field temperatures](temperatures.csv) of 2 and 2.5 °C on 27 April 2005 are preliminary and ungraded. E213284 and E214328 reference the creek by name but lie 350 and 1,004 m from its mapped Freshwater Atlas line (key 356362152). No stations were moved.
- [Eight upstream sites](upstream.csv) have waterbody ID 11215. The nearest, 58615, is 2.70 km from the inlet. On 19 August 1999 it recorded 18.53 m channel width, 13.27 m wetted width and 0.63 m pool depth. The average-depth field is retained verbatim due to unit ambiguity. [The methods manual](https://www2.gov.bc.ca/assets/gov/environment/natural-resource-stewardship/nr-laws-policy/risc/recce2c.pdf) distinguishes pool and bankfull measures. None were transferred to the two zones.

## Reproduce

Run from this directory with the project environment and the study's derived network and DEM. See the [archive](historical_sources.json), [satellite](satellite_sources.json) and [provincial](sources.json) manifests for file hashes and requests. The seismic check needs Poppler's `pdftocairo`, the original `../../raw/aris36142.pdf` and the optical transect CSV. The historical script embeds manual reads. The other two scripts fetch missing subsets into `../../tmp/new_water` when requested. Omit `--download` to use a populated cache. By default the scripts compare to the published tables. Use `--write` only to regenerate them.

```sh
python historical.py
python drift1959.py
python seismic.py
python extract.py --download
python satellite.py --download
```

Run `python seismic_relief.py` to check the relative shapes. It reads the mesh built by [the model preparation](../water_fields.py) and [relief scenario](../relief.py) or, when the cache is absent, the archived `outputs/wingdam_surveys/flow/relief_cells.npz`.
