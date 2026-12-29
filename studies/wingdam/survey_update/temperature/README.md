# Water properties as a sensitivity test

The 1939 reference holds kinematic viscosity at 10⁻⁶ m²/s for comparability with earlier runs. No thermometer record matched the dates and locations of these historical flows. The following tests isolate a change in particle settling and entrainment. They do not reconstruct 1939 temperatures.

* [LIG001](https://bcmoe-prod.aquaticinformatics.net/Data/Location/Summary/Location/LIG001/Interval/Latest) on Lightning Creek at Swift River FSR is approximately 7.78 km from the downstream end of the study by straight-line distance. The official BC station viewer includes a water temperature logger export. [Station metadata](station.json) give the file digest, coordinates and status. The export lacks individual quality grades.
* From 27 April through 31 May 2018 the [daily table](daily.csv) uses all 840 consecutive hourly readings in the source's fixed UTC−08:00 time base. Day means range from 1.12 to 7.86 °C and average 4.66 °C. The [forcing file](forcing.csv) retains the observation date separately from the corresponding calendar day of 1939. The 35 values repeat with the discharge block.
* [Two preliminary field records](../water/temperatures.csv) give 2.0 and 2.5 °C on 27 April 2005. The [permit check](../rock/technical.md) supports the station names but their map positions conflict with the creek. We tested each temperature separately as a constant, without moving the stations. The [1995 fisheries card](../gravel/README.md) records 11.5 °C in September, also tested separately.

## Conversion and reproduction

At pressure 0.1 MPa, calculate density and dynamic viscosity at the observed temperature using `iapws==1.5.4`, [IAPWS-95](https://iapws.org/technical-guidance/release/95) and the [2008 viscosity formulation](https://iapws.org/technical-guidance/release/viscosity). Kinematic viscosity is the ratio μ/ρ. For the daily alternative this gives 1.39–1.72 × 10⁻⁶ m²/s. The particle and hydraulic equations retain the reference density 1,000 kg/m³. The calculation tests only the effect of viscosity. The [spot conversions](../viscosity.csv) and [particle response](../response.csv) show the change for each grain class.

In the 1939 continuous-shear runs, transferring the downstream daily series changed the mean held count from 50.50 to 49.63 in Zone 08 and from 43.25 to 39.94 in Zone 18. The thermal history, pressure and location remain uncertain. There is no direct calibration of settling or mobility from these numbers.

Run from `studies/wingdam` with the survey extra.

```bash
python survey_update/properties.py
python survey_update/logger.py
```

To check against the original observation file, use `python survey_update/logger.py --raw path/to/export.csv`. Download and unzip the water temperature logger member from **Export all Data (CSV)** at the linked station. The check expects the exact file and 8,807 unique hourly records as retrieved. A changed archive requires review. Offline model runs read the supplied forcing table and do not import IAPWS.
