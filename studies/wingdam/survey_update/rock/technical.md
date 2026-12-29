# What the project maps show in the modern channel

Two maps published through the BC Geological Survey show the water surface in the **downstream half of each zone**. The apparent span is about **14 m in Zone 08** and **9 m in Zone 18** across the sections that can be read. The photographs have no matched gauge heights. The difference could reflect river stage, timing, vegetation, shallow gravel or the image processing. It cannot establish that one reach carries less water than the other.

| Optical check | Zone 08 | Zone 18 |
|---|---:|---:|
| Readable lines out of 12 | 6 | 6 |
| Distance downstream from inlet | 1,086.5–1,146.5 m | 2,527.1–2,587.1 m |
| Apparent span, range | 13.00–14.25 m | 6.50–13.00 m |
| Apparent span, median | 13.75 m | 8.75 m |
| Median using tighter / looser colour limits | 12.50 / 14.63 m | 8.25 / 10.13 m |
| Printed image sampling | 0.60 m/pixel | 0.34 m/pixel |

The digits allow calculation checks. Actual bank positions may differ by several metres. The sensitivity limits describe choices in reading an image. They have no statistical confidence level.

## Evidence and position checks

**Zone 08.** [ARIS 39999, figure 74, PDF p. 171](https://apps.nrs.gov.bc.ca/pub/aris/Report/39999.pdf/#page=171) shows the Sanderson area. The map dates to 5 May 2021. Its aerial image has no verified acquisition date. An affine fit uses [eight logged drill collars](drill_casing.csv) as marked on the figure. The root mean square residual is 0.32 m. This measures the internal fit of symbols to records. All are south of the sections, so absolute position is less certain. The six upstream lines extend beyond the image. The [sample 59503 field value](../../bed_evidence/channel_samples.csv) has no verified width units or simultaneous photograph.

**Zone 18.** [ARIS 35196, PDF pp. 26–27](https://apps.nrs.gov.bc.ca/pub/aris/Report/35196.pdf/#page=26) identifies the 22 June 2014 Eagle Mapping flight and a 0.15 m orthophoto. We measured the coarser reproduction in figure 5’s inset. The 16 January 2015 date is the map date. [ARIS 36142, figure 5](https://apps.nrs.gov.bc.ca/pub/aris/Report/36142.pdf/#page=27) repeats the identical inset. The six upstream lines intersect a coloured overlay representing the buried channel and are excluded. The inset’s 200 m grid supplies three eastings and two northings. The estimated bridge position differs by about 5.4 m from the [two road crossings](../terrain/crossings.csv) near station 2,390 m. Overprinted graphics obscure the bridge. The road check did not adjust the fit.

## How the spans were measured

[technical.csv](technical.csv) contains lines 7–12 of 12 equal subreach midpoints per zone. Both maps specify NAD83 UTM 10N. The [calculation](technical.py) transforms the study grid, EPSG:3157, to EPSG:26910. It uses a local tangent between positions 15 m upstream and downstream. Each 140 m section starts 70 m to the right of the centreline looking downstream. The signed offsets increase to the left. The 140 m extent defines a line for comparison with model cells.

Within 18 m of the centreline on either side, the script samples bilinearly at 0.25 m intervals. Interpolation adds no image resolution. Five parallel profiles across a 2 m strip supply the median colour, followed by a three-sample median filter. The main bounds on red, green minus red and blue minus red, in 8-bit levels, are [80, 140], [−5, 9], [0, 16] in Zone 08 and [125, 195], [3, 21], [−10, 18] in Zone 18. These are local choices from visual inspection of water, trees and light bars in each reproduction. The algorithm joins gaps up to 1 m and measures the contiguous band containing the line centre. It may miss shaded water or include submerged bars, glare and small dry gaps.

The table also tests shifting profiles 4 m each way along the channel. The upstream trial on line 7 is omitted near the frame or overlay. Zone 18 line 8 is particularly sensitive to a bright patch, spanning 3.75–10.50 m across colour choices. The [paired hydraulic comparison](../measurements.py) uses these sections to check spatial plausibility. They supply neither submerged elevations nor a calibrated discharge, sediment size or trap opening.

## Regulator and technical checks

- [BC permit 11088, amended 31 May 2017](https://j200.gov.bc.ca/pub/ams/download.aspx?PosseObjectId=176153470#page=9), sections 4.1–4.3 and [table 2](https://j200.gov.bc.ca/pub/ams/download.aspx?PosseObjectId=176153470#page=14), identifies E214328 as Site A, 40 m upstream of the bridge, and E213284 as Site J, about 800 m below the discharge. E214329 and E214330 are settling ponds. The permit confirms station identities, but the [published coordinates](../water/locations.csv) for A and J conflict with the channel. Its plan has no scale. The flow meters measure mine effluent. The [2010 amendment notice](https://www.bclaws.gov.bc.ca/civix/document/id/bcgaz1/bcgaz1/398129642) concerns proposed dewatering volumes.
- Omineca [retracted technical disclosures](https://www.accessnewswire.com/newsroom/en/omineca-announces-retraction-of-technical-report-and-associated-news-releases-517493) from its March 2016 report and [announced a replacement](https://www.accessnewswire.com/518549/omineca-announces-filing-of-updated-technical-report-for-the-wingdam-property) dated July 2016. The replacement link returned HTTP 404. The table uses only the two ARIS maps. [Issuer sections](https://ominecaminingandmetals.com/site/assets/files/5690/october_2022_omm_update.pdf#page=11) illustrate a palaeochannel. [ARIS 39089](https://apps.nrs.gov.bc.ca/pub/aris/Report/39089.pdf/#page=3) is several kilometres upstream. None of these checks supplies submerged-bed soundings, a measured bed-particle distribution or exposed crack geometry within the two segments.

## Reproduce

Run `python studies/wingdam/survey_update/rock/technical.py` to check geometry and archived spans. To remeasure from the images, save both PDFs named under `maps` in [technical_sources.json](technical_sources.json) together. Install Poppler and append `--archive DIRECTORY`. Add `--output path/to/check.csv` to export the new table. The source hashes are checked before reading. Rasterisation can vary across Poppler versions. No source photographs are distributed here.

The [rock observations](README.md) were also checked against the revised 29-discharge grid. All six creek sample positions intersected connected water at every discharge. The nearest recorded joint or fracture lay 471.7 m outside connected water, and the closest of the 21 drill collars lay 17.4 m outside. Repeat from the project root with the updated simulation archive available.

```bash
python studies/wingdam/survey_update/rock/screen.py \
  --cells outputs/wingdam_surveys/flow/cells.npz \
  --output studies/wingdam/tmp/rock_recheck
```
