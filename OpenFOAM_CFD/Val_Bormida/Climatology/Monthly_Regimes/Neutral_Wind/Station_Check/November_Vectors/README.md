# November transfer of neutral wind fields to Dego–Girini

The hourly reference wind measured in the valley at Cairo–Mazzucca tracks the Dego anemometer considerably better than the wind at the Colle di Cadibona pass during the supported hours of November 2026. A second question is how much information the solved terrain field adds to that reference wind.

### Hourly comparisons

For the interpretation in which an OPAS timestamp starts a civil-time hour in November (CET), 428 of 720 UTC target hours meet the criteria for both field libraries. All methods use those same hours. Of these, 391 have an accepted Dego wind direction at a speed of at least 0.5 m/s. Mean absolute speed error uses all 428 hours. Mean vector error is the average Euclidean distance between horizontal velocity vectors over those 391 hours. All errors are in metres per second.

| Input or estimate | Mean absolute speed error | Mean vector error |
| --- | ---: | ---: |
| Historical November means at Dego, by six-hour UTC block | 0.590 | 1.401 |
| Measured at Mazzucca | 0.562 | 1.400 |
| Mazzucca with the solved speed response alone | 0.534 | 1.351 |
| Mazzucca with solved speed response and directional turning | 0.534 | 1.373 |
| Two fixed Mazzucca cases, using their actual solved vectors | 0.612 | 1.449 |
| Measured at Cadibona | 4.518 | 5.442 |
| Cadibona with solved speed response and directional turning | 3.781 | 4.751 |

The Mazzucca field's speed adjustment reduces the mean absolute speed error by 0.028 m/s relative to the raw station input. The paired 95% UTC-day bootstrap interval for that difference is −0.052 to −0.003 m/s. The corresponding direction adjustment increases mean vector error by 0.021 m/s compared with retaining the measured Mazzucca bearing at the same adjusted speed (0.014 to 0.029 m/s). Its speed and vector differences relative to local climatology both have intervals spanning zero. These results support a limited attenuation effect in this month. They provide no evidence for improved directional steering at Dego. The strongest observed change comes from the choice of reference station.

On the same CET-start cohort, the two sectors account for 386 north-westerly and 42 south-easterly hours at Mazzucca. The speed MAE of the Mazzucca response is 0.506 and 0.791 m/s respectively. These unequal sample sizes and the absence of other sectors limit generalisation. Case names refer to the direction wind **comes from**.

### Physical fields and temporal independence

The two 500 m, dry, neutral, steady OpenFOAM fields NW_60 and SE_60 used the sector median speed and mean bearing from the **same November 2026 OPAS record**. The Dego measurements were independent of those solves. The two configurations were not fixed before observing the November inputs. The 36 Cadibona-driven catalogue solves correspond to selected 2021–2025 hours. They are 36 catalogue entries with 34 distinct velocity arrays at ten inlet directions. November 2026 is outside their selection period. Numbers refer to station samples from the first layer, about 10 m above model terrain. The nearest Dego cell is 190 m from the instrument location, the model surface is at 421 m and station elevation is 450 m. At Cadibona those values are 215 m, 320 m and 385 m. Anemometer mounting heights have not been verified. All 36 catalogue solves reached their iteration limit.

The hourly transfer estimate uses the complex east/north velocity at Dego divided by the inlet vector and multiplies that ratio by the observed upstream horizontal wind for each evaluation hour. This transfers the simulated relative speed and turning. Each NW/SE OPAS sector uses its own solved field. For Cadibona we select the closest available inlet direction within 22.5° of its measured bearing, averaging complex response coefficients across distinct native fields tied at that direction; duplicate velocity arrays are counted once. Terrain, stability and turbulence are unchanged. This reconstruction does not solve a new hourly flow. The output also reports the two fixed solutions with their native speeds and bearings. For the reference-normalised sensitivity the denominator is the modelled wind at the reference station instead of the imposed boundary vector.

Normalization to the resolved Cadibona station does not cure the catalogue overprediction. On the 36 original case hours the speed MAE changes from 2.662 to 2.706 m/s. The raw pass error is 3.214 m/s. The corresponding mean vector errors on 26 directional hours are 3.844, 3.951 and 4.318 m/s. The Dego observations helped select those historical regimes, so this part is a diagnostic of the original fields and is distinct from the November test.

### Cohorts and clock ambiguity

The two OMIRL series identify the start and end of UTC hourly intervals. The OPAS labels have no time-zone offset or interval endpoint. We use UTC start, civil-time start, and civil-time end as alternative interpretations of each unchanged OPAS string. They give 430/390, 428/391 and 427/387 joint hours for speed/vector comparisons respectively. Both upstream stations must have non-calm winds with usable directions. Mazzucca must be in NW or SE and the Cadibona direction must be in catalogue support. The scalar metric retains calm Dego observations. Vector comparisons require Dego speed ≥0.5 m/s and a valid direction. Directional errors also require predicted speed ≥0.5 m/s and have their own denominators.

The scalar/vector historical reference is specific to November and six-hour UTC blocks, estimated from 2,872 November observations in 2021–2024 after excluding the selected or actually used catalogue hours. The historical speed mean includes calm hours. The mean horizontal vector uses moving winds with valid directions, matching the defined vector target. Relative differences are paired by hour. The reported intervals resample complete observed UTC days with replacement, with 3,000 draws and a fixed seed; persistence across days and between-year uncertainty are outside that calculation.

Repeating every method on the 279 hours eligible under **all three** interpretations keeps both the reference sites and the Dego observations identical across the clock sensitivity. Full aggregate results, coverage, sector splits, paired uncertainty, biases, vector RMSEs and angular errors are in [scores.json](scores.json). These are wind comparisons at one instrument. They do not measure concentrations, plume transport or population exposure.

### Reproduce

Python 3 and NumPy are sufficient. Obtain the two station files for November 2026 and the five Dego annual files from 2021–2025. Keep each original OMIRL CSV with its acquisition JSON. The checker verifies the CSV byte hashes against those receipts. Supply the archived OPAS 1043 JSON containing the first-level validated November measurements. The published output records the SHA-256 of every input, including that OPAS file. The raw station files are not included. [Liguria public meteorological data](https://ambientepub.regione.liguria.it/SiraQualMeteo/script/) · [ISPRA OPAS, Mazzucca](https://opas.isprambiente.it/ws/val/SV-MAZZUCCA-MONTENOTTE.json)

```sh
python3 compare.py /path/to/omirl_hourly_wind /path/to/1043.json reproduced.json
python3 verify.py /path/to/omirl_hourly_wind /path/to/1043.json --scores reproduced.json
```

[model_catalog.json](model_catalog.json) contains the numeric model inputs, reference and Dego sampled vectors (stored as speed and true wind-from bearing), native velocity field hashes and programme dates. It omits target observations. To recreate it from the original wind study, run `python3 extract_models.py /path/to/wind model_catalog.json`. [Verification](verify.py) independently evaluates the 36 native-hour errors by the law of cosines and checks the vector conventions for both normalisations of all 38 fields.
