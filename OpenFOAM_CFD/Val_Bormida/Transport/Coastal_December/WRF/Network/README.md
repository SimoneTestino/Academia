# Wind stations across the coastal domain

**Independent spatial check, 5–8 December 2026.** The 12 December catalogue snapshot covers the union of two 50 km circles centred on the Ferrania and Cengio scenario points. Coordinates and distances use EPSG:32632. The 121 × 130 km transport domain contains both circles. The inventory covers the named public feeds at capture time. It cannot establish that every physical mast or every temporarily offline instrument was listed.

## What was measured

| Feed | Sites in scope | Time support and treatment |
| --- | ---: | --- |
| [OMIRL wind stations](https://omirl.regione.liguria.it/Omirl/rest/stations/Vento) and [Regione Liguria / ARPAL archive](https://ambientepub.regione.liguria.it/SiraQualMeteo/script/PubAccessoDatiMeteo.asp) | 19 | 1,824 accepted hourly mean speeds over 96 UTC hours. Each label starts a one-hour interval. At least 0.5 m/s and a prevailing bearing in (0°, 360°] give 1,721 usable directions. |
| [Arpa Piemonte wind stations](https://www.arpa.piemonte.it/rischi_naturali/snippets_arpa_graphs/tabella_velv/) | 12 | Seven-day feed intersects 6–8 December. Wind speed and direction are samples at the UTC hour mark according to the [provider guide, pp. 1–2](https://www.arpa.piemonte.it/rischi_naturali/document/Guida_alla_lettura_dei_dati_dati_in_tempo_reale.pdf). Only the eight sites with both sensors listed at 10 m are eligible for the WRF10 comparison. |
| [ISPRA OPAS / ARPAL](https://opas.isprambiente.it/str_dataview_station/1043) | 5 nearby air sites checked | Mazzucca provides 96 speed and direction pairs. It supplies the neutral RANS inlet and is excluded as a validation target. OPAS times use a working assumption of CET interval start. Bragno, Villa Sanguinetti, Carcare and Rio Parasacco have 96 rows each without wind pairs. |
| [LIMET Cairo, Strada Ferrere](https://retelimet.centrometeoligure.it/stazioni/meteo-cairo-montenotte/web/home.php?station=cairo-montenotte) | 1 | Cumulus wind feeds returned samples from 8–11 June. No December comparison is possible from that capture. |

For Liguria the regional WFS layer M1042:L2590 links catalogue codes to SIRA identifiers. All 19 WFS point geometries were erroneous in this capture, repeating longitude −4.35610965° at latitude 0°. Instead the acquisition checks each live longitude, latitude, station code, description and elevation against the corresponding SIRA station sheet. Site elevations refer to mean sea level. The cards do not establish the anemometer height. A comparison at 10 m above model terrain is consequently provisional. The mean speed and prevailing direction fields have separate quality checks, including station, hour boundaries, valid flags, footer totals and archive receipt. Bearing exclusions retain the corresponding valid speeds. A site marked eligible can be a donor. The [conditioning protocol](../../Conditioning/) specifies holdouts and folds.

For Piemonte the GeoJSON speed and direction feeds are linked by the nine-digit site identifier. The alternate [real-time API](https://utility.arpa.piemonte.it/api_realtime/docs) starts at 22:00 UTC on 8 December in this capture. Its km/h stream duplicates sites and cannot support the two target instants. We use only the directly reported m/s and degrees from the seven-day feeds. Point coordinates are consistent with provider UTM metadata to within 25 m. At Alba Tanaro the sensors are listed at 8 and 6 m, at Bra both at 3 m, at Mombarcaro both at 2.3 m and at Rifugio Mondovì at 7 and 6.78 m. We did not extrapolate these readings to 10 m. Bergalli is the Saliceto wind station, distinct from the Moizo air station.

## Independent check on the wind supplied to transport

At **11:00 UTC on 8 December**, ten Piemonte sites have speed with automatic quality OK/0. Six also meet the height requirement. Bergalli has no sample and Montaldo Scarampi has a flagged zero. The first target, 08:00 UTC on 5 December, precedes the retained window. The six Piemonte sites were outside the project conditioning inputs. This does not establish independence from the upstream meteorological forecast system.

| Field at the same six stations | MAE (m/s) | NMAE | Within ±20% | Mean absolute angular error, four common bearings |
| --- | ---: | ---: | ---: | ---: |
| Native WRF 10 m | 2.479 | 131.6% | 2/6 | 103.7° |
| WRF projected in OpenFOAM | 2.492 | 132.3% | 2/6 | 104.1° |
| Neutral RANS | 3.039 | 161.3% | 1/6 | 67.4° |
| OMIRL-conditioned WRF projected in OpenFOAM | 2.575 | 136.7% | 2/6 | 102.2° |

The conditioned wind is too strong at Ponzone Bric Berton (7.33 vs 1.10 m/s) and Bric Castellaro (5.79 vs 1.30 m/s), and too weak at Colle San Bernardo (3.51 vs 7.30 m/s). Those three account for 93.9% of the absolute speed error. At Ponzone the predicted wind comes from about 177°, compared with 24° observed. This single time does not support a systematic correction or quantitative concentration forecasts.

Each sampled OpenFOAM velocity digest matches **both** the Cengio and Ferrania transport inputs for its method. The nearest OMIRL conditioning donor is 12.8 km from a test site. Native WRF vectors are sampled by barycentric interpolation in the projected mass grid after rotation to geographic east and north. The first OpenFOAM layer is sampled bilinearly and corrected for grid convergence. Local model ground and actual cell-centre height are recorded separately. At Monte Malanotte the model ground is about 243 m below the site, despite relatively close speed in this single comparison. A good speed match does not establish a correct wind vector.

## Longer comparison with native WRF only

Across the eight eligible stations, 412 of 576 possible station-hours from 6–8 December pass the strict automatic flag screen. The point-weighted NMAE is **48.23%**, MAE 1.415 m/s and bias −0.274 m/s. Only 110 of 412 samples meet the speed tolerance. On 369 directional pairs the mean absolute wrapped difference is 41.61°. Site coverage ranges from three samples at Bergalli to 72 at Colle San Bernardo. At the latter the bias is −2.29 m/s. Bric Castellaro has +1.43 m/s over 65 samples. These opposing errors make a common speed multiplier unsuitable.

The primary filter requires OK/0 and finite observations. Of 12 observed speeds below 0.5 m/s one is detected, with nine false alarms. As a sensitivity check, counting 54 VSD/0 or VTA/0 records literally as zero gives 54.85% NMAE over 466 samples and six detections among 66 low speeds. These flagged zeros have uncertain meaning. Missing values never count as zero. Neither calculation estimates the seasonal frequency of calms.

NMAE is 100 times the sum of absolute speed errors divided by the sum of observed speeds. It can exceed 100%. The per-sample 20% band applies only to positive observed speed. Angles use the shorter arc when both speeds are at least 0.5 m/s and both directions are available. The comparison of all methods uses the same four directions. The full report also gives each method's own sample count. Ten-metre point samples, hourly means and stationary calculations have different time support and must remain separate.

## Replay

Run from the public Val_Bormida project root with Python, pyproj, NumPy, SciPy and curl. Set WORK to a writable directory. The OMIRL command reuses the roster frozen at capture. An empty cache downloads the 19 exports. A populated cache rechecks receipts and decodes the archived exports. Add `--discover` only to audit a fresh station catalogue separately.

```sh
COASTAL=Transport/Coastal_December
NETWORK=$COASTAL/WRF/Network
python "$NETWORK/scripts/network.py" "$WORK/network-cache" "$WORK/stations.json"
OMIRL_CAPTURE="$WORK/network-cache" python "$NETWORK/scripts/test_network.py"
```

The public station reference keeps the two hours used by the stationary calculations. Use the regenerated 96-hour file for the broader WRF comparison. Piemonte and auxiliary feeds roll over. Their archived extracts and source hashes are in `data/`. Reprocessing original provider captures with `piemonte.py CACHE OUTPUT --compact` and `context.py CACHE OUTPUT` requires the original observation window. The compact Piemonte extract retains only the two targets, the other valid samples needed for the scores, and the timestamp flags needed for the zero sensitivity check.

For a replay without writing into the project, point WRF_DATA to the parent [WRF data](../data/) or the corresponding reconstructed folder containing `native-8.npz`, `source-8.json` and `surface-series.npz`. Omit the series and add `--instant-only` for the six-site calculation alone.

```sh
mkdir -p "$WORK/piemonte"
cp "$NETWORK/data/piemonte.json" "$NETWORK/data/piemonte-openfoam.json" "$WORK/piemonte/"
python "$NETWORK/scripts/check_piemonte.py" "$COASTAL" "$WRF_DATA" "$WORK/piemonte"
```

Adding `--native PATH_TO_NATIVE_CASES --conditioned PATH_TO_CONDITIONED_CASES` resamples the original velocity matrices using the [conditioning code](../../Conditioning/scripts/condition.py). Without those paths the script verifies the saved east/north samples against transport field identities and reproduces the error statistics. Small floating-point differences between library versions are possible.

Observation credits belong to Regione Liguria / ARPAL, ISPRA OPAS, Arpa Piemonte and LIMET. The forecast comes from [University of Naples Parthenope](https://data.meteo.uniparthenope.it/). See [data terms](../../../../DATA-LICENCES.md) and [Arpa Piemonte terms](https://www.arpa.piemonte.it/note-legali). The public Piemonte extract is a transformation of the agency's CC BY 4.0 data. The MIT code licence does not alter provider terms.

## When do Stella and Dego disagree?

A [single-station exclusion](../../Conditioning/data/donor-check.json) showed that Stella–Burdone strongly influenced the Dego adjustment on 5 December. The following comparison tests whether the two instruments report similar **directions** at the same time. It does not use either temperature to correct the model. The two sites are about 14 km apart and differ in altitude and exposure. A contrast between their screen temperatures is a horizontal comparison, not a sounding above Dego.

[Reproducible calculations](scripts/station_contrasts.py) · [Results and sample counts](data/station-contrasts.json) · [ARPAL / Regione Liguria hourly measurements](https://ambientepub.regione.liguria.it/SiraQualMeteo/script/PubAccessoDatiMeteo.asp)

| Period | Stella warmer than Dego · mean angular separation (hours) | Stella cooler or equal (hours) | Days with larger separation when Stella was warmer |
| --- | ---: | ---: | ---: |
| 5–8 December 2026 | 99.1° (61) | 32.3° (28) | 4 / 4 |
| November 2026 | 92.9° (277) | 37.5° (371) | 22 / 24 |
| January 2024 | 81.8° (165) | 40.6° (247) | 16 / 23 |

Use accepted UTC hourly readings of both temperatures, speeds and prevailing bearings. Speeds must reach 0.5 m/s at both sites and bearings must be resolved. Each hourly separation is the shorter angle on the compass. The last column compares the two conditional means within a single UTC day and counts only dates with usable observations in both groups. The December cases motivated this exploratory test. The additional periods were already in the project archive, so this is a retrospective check.

In November, even restricting Dego to speeds from 0.5 to below 2 m/s, separation averages 97.5° against 47.6°. It is larger with a warmer Stella on 19 of 23 comparable days. For January that contrast weakens to 83.4° against 68.7° and 12 of 20 days. Temperature differences, time of day and wind exposure can covary. A mechanism involving decoupled valley flow remains plausible and unproven. Testing it requires vertical observations and new episodes. These results do not alter any of the twelve tracer fields.

To repeat the check from the Val_Bormida project root, choose a new local cache. The script reuses the [screen-temperature adapter](../../../../Climatology/Monthly_Regimes/Neutral_Wind/Station_Check/Low_Wind_Audit/scripts/temperature_sources.py) and the wind adapter, validates station identities, checksums, units and flags, and writes aggregate diagnostics. The December temperature query requests a full calendar month and uses only the four stated dates. Later archive revisions may alter the source files.

```sh
NETWORK=Transport/Coastal_December/WRF/Network
python "$NETWORK/scripts/station_contrasts.py" "$WORK/contrasts" "$WORK/contrasts.json" --fetch
```

Omit `--fetch` for offline replay. The three historical comparisons were checked against both the existing wind archive and new period-specific downloads. Their aggregate results were identical.
