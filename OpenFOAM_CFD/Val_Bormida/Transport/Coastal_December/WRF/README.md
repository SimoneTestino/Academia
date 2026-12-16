# Coastal WRF winds and hourly station checks

See the [subsequent five-day check](Verification/) and [twelve months of hourly tests](Verification/ICON/). A station history can improve estimated surface speeds. The largest gains require observations at that location. We test the three-dimensional winds separately before using them in transport experiments.

Two archived three-dimensional WRF fields from the University of Naples Parthenope drive the terrain-following OpenFOAM scalar calculation. They are valid at 08:00 UTC on 5 December and 11:00 UTC on 8 December 2026. Each run holds its respective meteorological field steady. The original domain uses 5 km grid spacing and 55 mass levels. The compact geographic crops retain the vertical range needed for the 4 km transport lid.

The source receipts include the original HTTPS URLs, timestamps, forecast metadata, byte lengths and SHA-256 digests. Native grid-relative vectors are destaggered and rotated to true east and north. The angle of grid east is checked independently against the geodesic between neighbouring mass points. Height is derived from geopotential. Remapping uses height above local ground and horizontal barycentric interpolation. Interpolating a 5 km forecast onto 1 km cells preserves the finer transport geometry but adds no independent meteorological resolution.

## Independent surface checks at 19 Ligurian sites

The [network inventory](Network/) identifies stations and the support of each observation. The [surface experiment](data/surface-verification.json) covers all 1,824 station-hours from 00 UTC on 5 December through 23 UTC on 8 December 2026. A second [forecast comparison](data/alternate-scores.json) uses the same intervals and frozen [ICON-2I and AROME HD cells](data/alternate-input.json). The three stations below were withheld together from the spatial analysis. The other stations were tested in geographic groups. Every test excludes potential donors at or within 1 km of the held group. Neither the withheld observations nor their error scores determine the spatial weights.

| Site | WRF 5 km | On 1 km grid | Neighbour observations | With ridge screen | ICON-2I | AROME HD |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Dego | 75.4% | 74.6% | 76.4% | 78.1% | 33.7% | 39.5% |
| Cadibona | 23.1% | 23.2% | 23.7% | 22.0% | 44.8% | 46.0% |
| Savona | 112.0% | 112.0% | 59.6% | 62.3% | 22.0% | 19.4% |

NMAE is the sum of absolute speed errors divided by the sum of measured speeds at each station. A zero denominator has no percentage. No tested product meets 20% at every station. Only one of 19 station scores meets the target with the neighbour analysis. It detects 3 of 36 observed hours below 0.5 m/s and raises 22 false alarms. For paired bearing checks the measurement must be resolved and both observation and mean model vectors must reach 0.5 m/s. Common directional samples are calculated separately for the WRF family and the two alternative forecasts. The observations give prevailing directions, so the vector derived from speed and direction is an approximation to the hourly mean vector.

At Savona 71.47% of the barycentric weight falls on vertices classified as sea. Renormalising the weights over the land vertex alone changes NMAE from 112.0% to 90.1%. The change tests spatial sampling and cannot isolate the physical cause of the residual. At Dego the reduced directional skill after adding nearby stations and the [single-donor and nine-cell checks](../Conditioning/) indicate a local representativeness problem. Neither coarser-grid sampling nor a common multiplicative bias explains all sites. AROME HD improves Savona but exceeds 40% at the pass. It supplies no three-dimensional forcing here.

The operator compares the mean of two endpoint speeds to each observed hourly speed. For the network analysis the hourly vector difference from the two-endpoint mean is applied to both endpoint fields using the spatial kernel in [the three-dimensional experiment](../Conditioning/). The ridge sensitivity excludes station pairs whose interpolated terrain exceeds the higher endpoint by more than 200 m. Sampling intervals along each transect are at most 250 m on the same 1 km grid. This was an exploratory test prompted by the Dego discrepancy. The analysis uses contemporary measurements and cannot be scored as a future forecast. OpenFOAM projection and scalar transport are run separately on only two instants. The interpolation and conservation steps do not create subgrid weather information.

### Reproduce the four-day test

Use an empty WORK directory. The reduced OMIRL example has only the two transport hours. Acquire all 96 intervals with the network script before reproducing the surface analysis. The archived WRF subset contains 97 georeferenced endpoint fields of east and north wind at 10 m above terrain, with source URLs and entity tags in [hourly-input.json](data/hourly-input.json). Array coordinates and native land mask are in [native-5.npz](data/native-5.npz). The complete surface check verifies prior station scores and applies synthetic perturbations to withheld observations to detect leakage.

```sh
C=Transport/Coastal_December
W="$C/WRF"
mkdir -p "$WORK/check"
cp "$W"/data/{hourly-input.json,station-scores.json,native-5.npz,native-8.npz,source-5.json,surface-series.npz,alternate-input.json} "$WORK/check/"
python "$W/Network/scripts/network.py" "$WORK/network-cache" "$WORK/stations.json"
python "$W/scripts/surface_verification.py" "$WORK/check" "$WORK/stations.json" "$C/data/mesh.npz"
python "$W/scripts/other_forecasts.py" "$WORK/check" "$WORK/stations.json"
python -m unittest discover -s "$W/scripts" -p test_surface.py
```

To reconstruct the WRF array independently, run `python "$W/scripts/surface_archive.py" "$WORK/check" "$WORK/wrf-cache" --workers 2` in the scratch copy. It requires HTTP range support. The two complete 3-D case times serve as cross-checks. The optional `--fetch` mode of `other_forecasts.py` requires a destination with no previous forecast snapshot. Archive revisions may prevent byte-for-byte reproduction. Forecast providers are [UniParthenope WRF](https://meteo.uniparthenope.it/open-data/), ItaliaMeteo–ARPAE and Météo-France via the [Open-Meteo historical forecast API](https://open-meteo.com/en/docs/historical-forecast-api). Observations are from Regione Liguria and ARPAL. [ARPA Piemonte](Network/) instantaneous data are evaluated separately.

## Reproduce the inputs and station checks

Run these commands from the Val_Bormida project root with Python, NumPy, h5py, SciPy, pyproj, certifi and curl. Set WORK to a writable working directory. Two compressed native crops, 97 small station-vector records and source receipts are distributed in this directory's data folder.

```sh
WRF=Transport/Coastal_December/WRF
PARSER=Climatology/Monthly_Regimes/Neutral_Wind/Station_Check/Low_Wind_Audit/scripts
mkdir -p "$WORK/forcing"
cp "$WRF"/data/native-*.npz "$WRF"/data/source-*.json "$WRF"/data/hourly-input.json "$WORK/forcing/"
python "$WRF/scripts/extract.py" 5 "$WORK/forcing" --remap-only
python "$WRF/scripts/extract.py" 8 "$WORK/forcing" --remap-only
python "$WRF/scripts/observations.py" . "$WORK/observed"
python "$WRF/scripts/hourly.py" "$WORK/forcing" "$WORK/observed" "$WORK/observed" "$PARSER"
python "$WRF/scripts/support.py" "$WORK/forcing" Transport/Coastal_December/data
```

Omit `--remap-only` to re-extract each snapshot from its original netCDF file. Start with an empty hourly input cache to re-extract the full series. Each HTTP range read is pinned to the provider ETag and checked for expected length. The shipped station scores contain aggregate errors and source digests. The replay fetches the provider observations and checks their receipts, quality flags and UTC intervals.

Each of the 96 observation intervals from 5 through 8 December is paired with the mean scalar speed at its two forecast endpoints. Direction uses the vector mean of the endpoints against the observed prevailing direction, only where both speeds are at least 0.5 m/s and the observation is a resolved bearing. OMIRL codes 0 and −1 are excluded for directions; 360° means north. The `within_cycle` sensitivity omits the four hours crossing a forecast cycle. Model and station heights and instantaneous versus interval quantities remain distinct. All three stations exceed the project's 20% normalised speed error criterion across these four days. At Dego on 5 December, a direction error of about 119° is already present before the continuity projection. The terrain-height comparison documents a representativeness issue; it does not isolate a causal fraction of the errors.

Forecast data are attributed to the University of Naples Parthenope, [open meteorological data, IODL 2.0](https://meteo.uniparthenope.it/open-data/). Observations are supplied through [Regione Liguria and ARPAL, OMIRL](https://ambientepub.regione.liguria.it/SiraQualMeteo/script/PubAccessoDatiMeteo.asp).

## A second meteorological model on the same station hours

We selected the operational ItaliaMeteo–ARPAE ICON-2I model (nominal 2 km) to test whether an independently produced wind field improves the surface estimates. All three stations have 96 hourly observations. For each model we average the two endpoint speeds to match the sampling interval. A directional comparison uses only hours for which the observation and both model vectors have a resolved bearing. The calm threshold is 0.5 m/s. NMAE is the absolute speed error averaged over the 96 hours divided by the observed mean speed at that station. [ItaliaMeteo model and historical archive](https://open-meteo.com/en/docs/historical-forecast-api) · [Frozen grid cells and endpoint values](data/icon-input.json) · [Scores and the two transport intervals](data/icon-comparison.json)

| Station | WRF speed MAE (m/s) | ICON speed MAE (m/s) | WRF / ICON NMAE | Jointly resolved hours | WRF / ICON mean bearing error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Dego–Girini | 1.226 | 0.547 | 75.4% / 33.7% | 68 | 59.6° / 23.7° |
| Colle di Cadibona | 1.698 | 3.294 | 23.1% / 44.8% | 95 | 30.0° / 11.4° |
| Savona–Istituto Nautico | 4.075 | 0.801 | 112.0% / 22.0% | 96 | 30.8° / 17.4° |

At Savona the ICON result substantially reduces the excessive coastal wind speed. At Cadibona it underestimates speed by 3.29 m/s on average. At Dego the bias changes sign from +1.18 to −0.50 m/s. ICON reports 14 false calms there, including the 5 December transport hour, while the instrument recorded no calm during the 96 hours. Neither model reaches the study’s 20% speed-error target at these three sites over the four days. Sampling, model terrain, physics and forecast cycles differ between products. The comparison cannot assign the improvement to grid spacing alone. Both forecasts may have used observations upstream in assimilation. The scores apply to retrospective hourly intervals at 10 m above model terrain. The eight transport scenarios use their original instantaneous winds. [Station comparison code](scripts/compare_icon.py) · [Open-Meteo attribution and data terms](https://open-meteo.com/en/terms)

After running the WRF hourly observation check above, reproduce the comparison with the frozen ICON input as follows.

```sh
python "$WRF/scripts/compare_icon.py" "$WORK/forcing/hourly-check.json" \
  "$WRF/data/icon-input.json" "$WORK/icon-comparison.json"
cmp "$WORK/icon-comparison.json" "$WRF/data/icon-comparison.json"
```

To retrieve the same grid cells again, supply a writable snapshot path and add `--fetch`. The snapshot retains the requested source URL, UTC coverage, model grid coordinates and elevations, and all 97 endpoints at each station.

## November calm detection at the three stations

Does ICON identify the hours when ventilation becomes weak at Dego? We selected the full calendar month of November 2026 before calculating these ICON scores. The test uses the same stations, 10 m forecast variables, UTC intervals and strict calm threshold of 0.5 m/s as the four December days. All 720 hours at each station have both an observed speed and two forecast endpoints. No threshold or forecast parameter was adjusted. OMIRL had already provided these observations for earlier studies of the valley.

| Station | Observed calm hours | Detected | Missed | False alarms | Speed MAE (m/s) | Signed bias (m/s) | NMAE | Mean bearing error (resolved hours) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Dego–Girini | 7 | 4 | 3 | 68 | 0.476 | −0.163 | 30.8% | 38.0° (570) |
| Colle di Cadibona | 0 | 0 | 0 | 2 | 2.145 | −2.044 | 37.2% | 23.3° (700) |
| Savona–Istituto Nautico | 0 | 0 | 0 | 0 | 0.985 | +0.198 | 24.3% | 18.6° (715) |

At Dego the seven observed calm hours fell into four separate spells. Only four of 72 ICON calm alerts coincided with an observed calm. The small number of observed spells limits estimates of detection probability. Cadibona and Savona saw no calm under this threshold, leaving detection probability undefined there. All three station-level speed errors exceed the project's 20% target. The test does not establish how a plume would travel during a calm.

Carrying the most recent hourly station observation forward gives a simple local reference. November provides 719 consecutive pairs at each station. At Dego, ICON detects four of seven calm hours with 67 false alarms on this common subset. Persistence detects three with four false alarms. Speed NMAE for ICON and persistence on the common hours is 30.8% and 23.8% at Dego, 37.1% and 11.6% at Cadibona, and 24.3% and 12.2% at Savona. The reference requires a working station with a recent reading. It supplies no spatial wind field. The ICON archive joins successive forecast cycles, so this is a retrospective check without a fixed lead time. Upstream use of individual local observations in assimilation was not verified. [Archive methods](https://open-meteo.com/en/docs/historical-forecast-api) · [Scores, missing hours and source hashes](data/icon-november-check.json)

The score uses the arithmetic mean of the two endpoint speeds and a speed-weighted circular mean for the bearing. The aggregate speed denominator is the sum of observed speeds across the scored hours. Signed bias is forecast minus observed. Bearing errors use the shortest arc and include only resolved observed bearings and model vectors of at least 0.5 m/s. In the persistence comparison, both methods use the same set of speed pairs and the same set of bearing pairs.

The [frozen ICON endpoints](data/icon-november-input.json) are credited to ItaliaMeteo–ARPAE via Open-Meteo under [CC BY 4.0](https://open-meteo.com/en/terms). The hourly observations come from [ARPAL / OMIRL, Regione Liguria](https://ambientepub.regione.liguria.it/SiraQualMeteo/script/PubAccessoDatiMeteo.asp). The extracts are retrieved directly from the provider. The regional adapter checks each source receipt, interval, quality flag and footer. A second retrieval returned identical hashes for the three observed series and the compact ICON snapshot. [Project data licences](../../../DATA-LICENCES.md)

From the Val_Bormida project root, reproduce this monthly check independently of the December WRF downloads. The second command compares the result byte for byte with the published scores.

```sh
WRF=Transport/Coastal_December/WRF
PARSER=Climatology/Monthly_Regimes/Neutral_Wind/Station_Check/Low_Wind_Audit/scripts
python "$WRF/scripts/november_icon.py" Climatology "$PARSER" "$WORK/nov-observed" \
  "$WRF/data/icon-november-input.json" "$WORK/icon-november-check.json" --fetch-observed
cmp "$WORK/icon-november-check.json" "$WRF/data/icon-november-check.json"
```

To refresh the model independently, use a writable snapshot path and add `--fetch-icon`. Revised provider readings or forecasts will change their digests.
