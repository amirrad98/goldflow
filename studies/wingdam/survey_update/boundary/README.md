# Testing the side wall at the Zone 13 bend

At 49.3 m³/s, we added 440 triangles covering 11,371.76 m² beyond the bend. All 45,018 original cells, terrain values, inlet cells and outlet edges stayed fixed. The [map and comparison](Boundary.png) show the old contact and the downstream response.

**Mean discharge-weighted shear changed by less than 0.0011% in Zones 08 and 18 in both tests.** The small change in Zone 18 reversed sign with initialization. Both zones kept their connected areas. No common connected cell in either zone crossed any of the five nominal grain thresholds.

| Area | Original shear in Pa | Change with normal depth in Pa | Change with dry start in Pa |
|---|---:|---:|---:|
| Zone 08 | 83.12 | +0.00020 | +0.00008 |
| Zone 13 | 91.32 | +0.01997 | +0.01998 |
| Zone 18 | 74.44 | +0.00077 | −0.00067 |
| Full channel | 105.94 | −0.00116 | +0.00113 |

At 2,160 seconds, both widened runs had a dry outer wall 17.84 m from the nearest connected triangle. Eight existing cells in Zone 13 lost inlet connection, reducing its connected area by 407.47 m². Its area-weighted shear rose 1.68%. The largest change among shared cells was 13.77 Pa in Zone 14. At a 1 cm cutoff, ten added cells connected in each test. At 2 cm none connected. The extra digits describe sensitivity at a common stopping time. They do not measure field accuracy.

Final volumes were 78,708.63 m³ in the original domain, 78,689.33 m³ with normal depth and 78,687.88 m³ with a dry extension. All runs received 106,488 m³. The largest absolute balance residual was below 2.65 × 10⁻⁸ m³. Over the final three 120 s intervals, outlet mismatch stayed under 0.39% and summed absolute cell storage changes stayed under 0.60% of interval inflow.

## Fixed inputs and assumptions

* The [Water Survey of Canada 08KE004](https://api.weather.gc.ca/collections/hydrometric-daily-mean/items?STATION_NUMBER=08KE004&limit=1000&f=json) daily mean on 16 May 1939 drives a steady ANUGA DE1 simulation on [GeoBC terrain from 8 June 2024](https://catalogue.data.gov.bc.ca/dataset/d08b2795-d192-4377-8056-eccef50296e6). This pairs different eras. Actual peak discharge and submerged topography remain unknown. All runs use estimated Manning n = 0.045 and an outlet stage of 925.09243 m.
* MeshPy joined the original 19 edges to a reflective outer line via E 569544 N 5877735 and E 569400 N 5877735 in EPSG:3157. Each bed elevation integrates the 1 m DEM over a triangle footprint. Ground returns cover 89.3% of the added area by occupied pixel. The lowest new wall cell has a mean elevation of 951.80 m CGVD2013. The normal-depth extension starts with 442.86 m³ of added water and the dry extension starts empty.
* The connected region requires depths above 2 cm along a shared-edge path to the inlet. The four old contacts span 46.54 m of boundary around stations 1,786–1,800 m. Three rely on a 22.80 mm link and the fourth on a 25.30 mm link. Raising this classification cutoff to 3 cm disconnects all four without changing the water solution.

## Reading the tables

[Reaches](reaches.csv) use forward unit discharge times triangle area as weights. [Zone means](zones.csv) weight reach values by length inside the zone. Shear represents total Manning resistance. Scour uses the 150 m moving mean. [Common cells](cell_overlap.csv) compare plan-area-weighted differences among triangles connected in both cases. The [cell table](changed_cells.csv) lists connectivity changes, threshold crossings and the largest shared-cell stress change. The five thresholds use total stress, 19,320 kg/m³ grains and water viscosity 10⁻⁶ m²/s. These comparisons cannot establish a change in parcel retention. Production fields and parcel runs remain unchanged.

[Runs](runs.csv) and [balance](balance.csv) include both end strips. Closure is storage change minus inlet and signed boundary volumes. The [seam](seam.csv), [depth thresholds](cutoffs.csv), [software and checksums](inputs.json) and [source licences](../../sources.json) support inspection.

## Reproduction

From `studies/wingdam` with the hydro2d and report extras, the scripts read the area-mean archive and fields under `outputs/wingdam_surveys/flow`. They reuse the full-precision control from `tmp/survey_flow`. If absent, run `python survey_update/boundary/trial.py control` first.

```bash
export OMP_NUM_THREADS=1
python survey_update/boundary/trial.py wide
python survey_update/boundary/trial.py dry
python survey_update/boundary/audit.py
python survey_update/boundary/figure.py
```

The audit checks input files, geometry, convergence, water conservation and the control against both exports. New solver files stay under `tmp/boundary`.
