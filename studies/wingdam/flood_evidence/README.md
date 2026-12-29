# What the Wingdam gauge can support

**Three high-flow pulses occur in a continuous 35-day sequence from 27 April through 31 May 1939.** Flow fell between each pair of crests. The second recession remained above the pooled 90th percentile before the third crest. There are two separate high-flow intervals in that spring under this threshold. Overbank flooding, independence of flood events, bankfull stage and recurrence intervals cannot be inferred from this series.

| Daily mean, m³/s | Approach | Crest | Recession |
|---|---|---|---|
| First rise | 27 Apr · 7.99 | 29 Apr · 21.3 | 12 May · 12.1 |
| Largest rise | 12 May · 12.1 | 16 May · 49.3 | 24 May · 15.9 |
| Secondary rise | 24 May · 15.9 | 25 May · 22.4 | 31 May · 13.1 |

The last day is the end of available observations in 1939. The recession may have continued. Dates shared across rows are single observations. The 35 daily means represent about **61.63 million m³** of water at the station, summing each mean over 86,400 s. Six days carry the agency estimate flag, specifically 30 April and 1, 2, 5, 10 and 27 May. None of the three crests carry it. The [agency explanation of flags](https://wateroffice.ec.gc.ca/contactus/faq_e.html) describes indirect estimation when measurements were unavailable. All values are daily averages. Interpolating between them cannot recover subdaily timing or instantaneous peaks.

## Independent check

Run `python studies/wingdam/flood_evidence/check.py` from the repository root. It rebuilds the two tables offline, checking every date, flag and daily mean in [the prepared series](../derived/daily.csv) against [the archived source](../raw/08KE004.geojson) rounded to 0.001 m³/s. Add `--refresh` to update [station and product availability](availability.json) via four small ECCC GeoMet queries.

- The [WSC availability table](https://wateroffice.ec.gc.ca/report/data_availability_e.html?parameter_type=Flow&station=08KE004&type=historical) shows only May–October 1938, April–May 1939 and June–August 1940. They account for all 337 days including 35 estimates. Split at every gap. Carry state within a continuous window only.
- [Crests](crests.csv) are local maxima at or above the pooled sample P90 of 13.68 m³/s, with at least 3.37 m³/s prominence, the pooled sample median. These are descriptive screens chosen to suppress minor fluctuations. The prominence is the vertical distance above the higher of the two base minima within the search bounded by larger peaks or the record ends, as calculated by [SciPy](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.peak_prominences.html). The same four crests survive any minimum prominence between 3.37 and 6 m³/s.
- [Exceedances](exceedances.csv) group strictly above-P90 days without gaps. Across all seasons there were three runs, one from 21–27 May 1938, then 29 April–7 May and 13–30 May 1939. No 1940 value met this screen. For a separate unflagged example in 1938, flow rose from 6.8 m³/s on 18 May to 22.5 on 23 May, falling to 4.73 on 14 June. No artificial flow links these seasons.

## Limits and provenance

[ECCC daily observations](https://api.weather.gc.ca/collections/hydrometric-daily-mean/items?STATION_NUMBER=08KE004&limit=1000&f=json) are attributed to Environment and Climate Change Canada under the [Open Government Licence – Canada](https://open.canada.ca/en/open-government-licence-canada). This analysis is independent. All stage fields in this series are null. The [local station search](https://api.weather.gc.ca/collections/hydrometric-stations/items?bbox=-122.01,53.01,-121.90,53.09&limit=100&f=json) found only discontinued station 08KE004. The station-specific annual peak, annual statistics and real-time collections returned zero records. A [February 2025 WSP report for BC, section 6](https://www2.gov.bc.ca/assets/gov/driving-and-transportation/transportation-infrastructure/contracting-with-the-province/documents/26201-0000/sch_t3_-_1_-_beaver_pass_-_hydrotechnical_design_report.pdf#page=11) also reports no recent WSC gauging of Lightning Creek and excluded this short record from its regional frequency study. Its upstream design flows are unsuitable as measurements here.

No verified Wingdam bankfull threshold, gauging cross section, bed grain survey, observer log or higher-frequency discharge series was found in those public hydrometric sources. A [provincial watershed overview](https://www.env.gov.bc.ca/cariboo/env_stewardship/wrp/reports/combined/cottonwood/cottonwood_overview/cottonwood_overview_final.html) describes mining disturbance and bank failures on Lightning Creek. These qualitative observations cannot supply sediment size or hydraulic parameters. Historical water forcing paired with contemporary terrain is a scenario study. Surveyed stages, channel sections and field sediment samples would be needed to test actual overtopping and transport.
