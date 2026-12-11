# Coastal WRF winds and hourly station checks

Two archived three-dimensional WRF fields from the University of Naples Parthenope drive the terrain-following OpenFOAM scalar calculation. They are valid at 08:00 UTC on 5 December and 11:00 UTC on 8 December 2026. Each run holds its respective meteorological field steady. The original domain uses 5 km grid spacing and 55 mass levels. The compact geographic crops retain the vertical range needed for the 4 km transport lid.

The source receipts include the original HTTPS URLs, timestamps, forecast metadata, byte lengths and SHA-256 digests. Native grid-relative vectors are destaggered and rotated to true east and north. The angle of grid east is checked independently against the geodesic between neighbouring mass points. Height is derived from geopotential. Remapping uses height above local ground and horizontal barycentric interpolation. Interpolating a 5 km forecast onto 1 km cells preserves the finer transport geometry but adds no independent meteorological resolution.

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
