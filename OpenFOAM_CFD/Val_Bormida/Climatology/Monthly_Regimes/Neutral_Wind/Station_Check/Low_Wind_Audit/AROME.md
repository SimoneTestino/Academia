# Archived mesoscale winds at Dego and Saliceto–Bergalli

We compared the Météo-France AROME France HD wind archive with the two valley stations for 2024. The archive provides time-varying atmospheric forecasts on a 0.01° distribution grid. Selecting this named model before scoring avoids mixing providers or choosing the best-performing model after comparing the readings. Its complete atmospheric evolution provides a benchmark for the local steady neutral CFD workflow. We have not driven a new CFD run with AROME in this test. [Open-Meteo archive and coverage](https://open-meteo.com/en/docs/historical-forecast-api) · [Provider wind product](https://open-meteo.com/en/docs/meteofrance-api)

## What reached each station

The archive stitches the early hours of successive operational runs. Forecast lead time varies. The API derives wind speed and direction from the horizontal components at **10 m above model ground**. We requested the nearest distributed grid point with elevation downscaling disabled and performed no horizontal interpolation. Dego selected 44.45° N, 8.34° E, model elevation 425 m above sea level, compared with a reported station elevation of 450 m. Bergalli selected 44.41° N, 8.18° E, model elevation 462 m, versus 385 m at the station. The anemometers' exact effective height and exposure have not both been independently established. The distributed grid elevations and sensor elevations refer to different physical surfaces.

At each cell 8,767 of 8,784 instants in calendar 2024 contain both wind components expressed as speed and bearing. The query also requests the first day of 2025 to close the last interval. At Dego we approximate the hourly scalar mean by the mean of the two model endpoint speeds. The model direction is taken from the mean of the two endpoint vectors. Equal opposite vectors have unresolved direction. OMIRL reports the prevailing wind direction over the hour. A two-endpoint vector mean can differ from the prevailing direction in winds that turn within the hour. At Bergalli we compare the forecast at the exact timestamp of the instantaneous measurement. For joining the two networks we use Bergalli at hourly interval end and also report a repeat at interval start. Five previously scored native 2024 hours are excluded. We require simultaneous valid measurements at both sites and the pass, a previous-hour target speed for the persistence comparison, and both matching AROME vectors. The more restricted CFD comparison also requires a moving pass wind and an available response within 22.5° of its direction. [Sources and hourly join](CHANNELING.md) · [Coverage, UTC and correction sensitivity](data/arome-2024.json)

Météo-France assimilates meteorological observations, including winds from standard weather stations. The archived API response supplies the wind, time and grid position but no list of observations used or rejected by the upstream forecasting system. Our workflow used no Dego or Bergalli data to fit AROME. We could not establish whether either site's data entered its assimilation cycles. The operational assimilation scheme also changed during 2024. These facts limit claims about fully independent station verification and year-to-year stability. [Surface observations used by AROME](https://nhess.copernicus.org/articles/25/429/2025/) · [Operational assimilation change](https://nhess.copernicus.org/articles/26/5769/2026/)

## Matched performance

The local neutral estimate uses transfers from the 28 archived OpenFOAM fields dated 2021–23. The NMAE divides the sum of absolute speed errors by the sum of observed speeds. The study's target is 20%. Persistence reuses the preceding measurement at the target, so it is available only where a sensor already operates.

| 2024 common hours with CFD support | Hours | Pass-only MAE | Neutral CFD MAE | AROME MAE | Other valley station MAE | Previous-hour persistence MAE | AROME NMAE |
|---|---:|---:|---:|---:|---:|---:|---:|
| Dego | 7,225 | 3.205 | 2.721 | **0.841** | 1.028 | 0.517 | 43.4% |
| Bergalli | 7,127 | 3.755 | 3.219 | **0.954** | 1.034 | 0.581 | 79.7% |

All MAEs are in m/s. A paired bootstrap with 3,000 draws over 53 consecutive seven-day blocks estimates the reduction in absolute speed error relative to the neutral CFD response at 1.60–2.17 m/s for Dego and 1.93–2.61 m/s for Bergalli (95% percentile intervals). These intervals describe variation among the 2024 blocks. Against the simultaneous measurement on the other valley branch on the broader all-methods hours, AROME's speed advantage is clear at Dego. At Bergalli the corresponding interval for AROME minus the neighbour is −0.111 to +0.023 m/s and includes zero. [Full paired comparisons](data/arome-2024.json)

| Station | Same moving hours for AROME and CFD | Mean absolute direction error, CFD → AROME | Observed calms | AROME hits | AROME false alarms | CFD hits | CFD false alarms |
|---|---:|---:|---:|---:|---:|---:|---:|
| Dego | 5,607 | 77.4° → 45.5° | 740 | 68 | 332 | 0 | 2 |
| Bergalli | 4,217 | 50.8° → 46.9° | 2,555 | 434 | 353 | 4 | 3 |

Calm means measured speed below 0.5 m/s. The direction comparison requires a valid observed bearing and at least 0.5 m/s in both estimates and the observation. The ranking is sensitive to additional selection at Bergalli. Requiring all other reference methods also to have moving winds and directions leaves 3,103 hours, on which the CFD and AROME errors are 40.1° and 41.3°. A full vector correction that adds the simultaneous other-branch observation minus its AROME wind to the local AROME vector increases speed error at both sites. It is not retained. [Common direction and calm tables](data/arome-2024.json)

For this sample, the archived mesoscale model is a more informative regional wind reference than transferring a neutral field from the pass. It still misses most observed calms at both sites, with substantial direction error. Testing a new local simulation that uses mesoscale wind and thermal profiles as boundaries would require a separate computational and observational check. The relative contributions of stratification, input wind, terrain resolution and assimilation remain unresolved by this comparison.

## Reproduction and attribution

The sources are Météo-France AROME via Open-Meteo, ARPAL/Regione Liguria for OMIRL and ARPA Piemonte for Bergalli (*Dati forniti dall’Agenzia Regionale per la Protezione Ambientale del Piemonte*). The script records the retrieval URL and original response SHA-256. A separate content digest covers the UTC timestamps, grid location and values while excluding the API's changing server-generation time. The machine-readable result includes digests for every station input. [Open-Meteo attribution and data terms](https://open-meteo.com/en/terms) · [Regional wind inputs](README.md)

```sh
python scripts/arome_wind.py capture /tmp/arome-wind-2024.json
python scripts/arome_wind.py score /tmp/arome-wind-2024.json \
  "$OMIRL_HISTORY" "$BERGALLI_2024" data/channeling-geometry.json /tmp/arome-scores.json
cmp /tmp/arome-scores.json data/arome-2024.json
python scripts/test_arome_wind.py
```
