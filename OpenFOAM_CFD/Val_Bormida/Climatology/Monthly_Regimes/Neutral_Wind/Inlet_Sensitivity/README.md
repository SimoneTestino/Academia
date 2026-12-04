# A matched OpenFOAM inlet experiment in the Bormida valley

This sensitivity test asks how much the chosen reference anemometer changes the simulated wind inside the valley. It uses actual simultaneous winds at Colle di Cadibona (exposed pass, regional OMIRL code ME00200) and Cairo–Mazzucca (valley, national OPAS code 1043). The target stations have no role in selecting the forcing.

## Results

The two runs used the wind observed on 4 November 2026 at 14:00 UTC. In 207 of the 327 eligible selection hours both stations had north-westerly winds. In the selected hour the pass measured 6.3 m/s from 315° and the valley measured 1.5 m/s from 313.6°. The resulting native solutions predicted 5.84 and 1.39 m/s at Dego, where the independent measurement was 2.30 m/s.

On the later test dates, the following scores compare the hourly amplitude transfers on matched hours at each site using the primary CET-start convention. Bias and MAE are in m/s.

| Withheld station | Hours | Pass bias | Valley bias | Pass MAE | Valley MAE | Measured valley wind alone, MAE |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Dego | 133 | +4.854 | +0.119 | 4.854 | 0.486 | 0.520 |
| Bergalli | 21 | +6.857 | +1.499 | 6.857 | 1.572 | 1.750 |
| Mombarcaro | 27 | +6.083 | -0.697 | 6.083 | 1.100 | 1.265 |

Dego contributes 13 days for scalar speed and 124 valid non-calm vectors. The reduction in speed MAE against direct use of the Mazzucca measurement is 0.033 m/s (paired 95% UTC-day bootstrap interval for the difference, −0.061 to −0.001). For horizontal vectors, direct use of Mazzucca's speed and bearing gives a mean error of 1.468 m/s, while the valley-field transfer gives 1.494 m/s. Most of the speed improvement comes from supplying a valley wind instead of the exposed pass wind. This comparison provides no evidence of improved directional accuracy at Dego. The two Piedmont stations contribute only two days each. Across the three OPAS clock interpretations at Dego, valley-forced speed MAE is 0.486–0.562 m/s and pass-forced speed MAE 4.841–4.915 m/s. Different clock choices change the eligible sample slightly; [the scores](results.json) also include common-hour comparisons.

Both meshes passed OpenFOAM's check. Each run stopped at the 1,300-iteration cap; the final initial pressure residuals were 0.00222 and 0.00254. The net relative boundary-flux imbalance was below 1 × 10⁻⁹ and the last 100-iteration velocity RMS change below 0.00011 m/s. These diagnostics constrain numerical drift and conservation at the checked mesh and iteration count. Other seasons, other sectors, thermal stratification and emissions remain outside this experiment.

For the original 36 cases, scaling each field to reproduce the measured speed exactly at the pass cell gives 2.706 m/s MAE at Dego compared with 2.662 m/s for the recorded fields. A pass-only normalisation did not resolve the representativeness error. [Original catalogue](../assets/index.json) · [Independent check on all three time conventions](verify.py)

## Design fixed before sampling targets

* Use the primary November time interpretation of CET interval start for OPAS and the explicitly recorded UTC interval starts for OMIRL. Select the most common pair of eight-sector wind directions during 1–15 November 2026 using only the two reference stations and jointly valid speeds of at least 0.5 m/s. Within the winning pair choose the actual hour minimising the sum of absolute fractional differences from the two median speeds. Break ties by the earlier UTC hour.
* Run two new source-free OpenCFD v2512 cases on the same terrain, initialisation method, turbulence closure, mesh, numerical controls, assumed 10 m inlet height and 0.30 m uniform roughness. The 60 × 60 × 13 mesh uses 500 m horizontal spacing and a first cell centred near 10 m AGL. The applied speed and direction are each station's actual measurements at the selected hour. In this experiment both reference stations reported north-westerlies. This design primarily tests the change in speed; the bearings and local terrain steering can also differ.
* Use 16–30 November 2026 for testing. Score both scenarios on identical UTC hours at each target, only when both inputs are valid and fall in the original joint sectors. Record the two fixed solutions, the two unmodified reference winds and a simple hourly surrogate from each terrain solution. The surrogate multiplies its entire velocity field by the positive ratio of the hourly input speed to the input speed of the solved case; it retains the solved direction. This operation preserves the zero-divergence condition up to numerical error and the relative spatial pattern by construction. Each new hourly wind is an approximation to a new momentum and turbulence solution. The two fixed vectors and their solver diagnostics are available independently of this approximation.
* Sample the first-layer horizontal vector at the cell containing the published station location. Report signed speed bias (estimate minus observation), MAE, RMSE, Euclidean vector error and its accepted non-calm sample count. Report day-paired bootstrap changes in speed MAE against both the pass-driven estimate and the unmodified Mazzucca measurement. Two days of target data give little information on between-day uncertainty. Repeat the time pairing under two other plausible OPAS timestamp conventions and on their common eligible hours. Interpretation of site-to-site differences also depends on local exposure and unconfirmed sensor mounting heights. The Piedmont feed reports km/h with timezone offsets; convert speeds to m/s and all times to UTC.

The 36 historical catalogue cases are a separate cohort. As an additional diagnostic we multiply each existing terrain field by the observed-to-modelled speed ratio at the pass cell and resample Dego. The corrected pass match can be obtained without reading the Dego measurement. This diagnostic tests whether applying the pass measurement at the domain boundary rather than at its station cell accounts for the excess at Dego.

## Reproduce

Use the project's Python environment (NumPy, SciPy, Rasterio and pyproj) and the existing OpenCFD v2512 installation and terrain raster. Historical ARPAL and Piedmont files retain the independent digital hashes recorded in the results. Set the following variables to the station CSV directory, the original OPAS JSON, the OpenFOAM environment script and the project Python executable. The two runs require approximately 70 MB combined.

```sh
export FOAM_BASHRC=/path/to/OpenFOAM-v2512/etc/bashrc
export WIND_PYTHON=/path/to/geo-environment/bin/python
archive=/path/to/source/05_GeoFAIR_Territory/2026-12-02/omirl_hourly_wind
opas=/path/to/source/03_GeoFAIR_Observations/2026-12-01/1043.json
./run.sh "$archive" "$opas" runs/cadibona cadibona
./run.sh "$archive" "$opas" runs/mazzucca mazzucca
"$WIND_PYTHON" evaluate.py "$archive" "$opas" runs results.json
"$WIND_PYTHON" verify.py "$archive" "$opas" results.json
```

[OMIRL meteorological data](https://ambientepub.regione.liguria.it/SiraQualMeteo/script/) · [ISPRA OPAS public observations, Cairo–Mazzucca](https://opas.isprambiente.it/ws/val/SV-MAZZUCCA-MONTENOTTE.json) · [Earlier November multi-regime comparison](../Station_Check/November_Vectors/README.md)

Prior field research illustrates the distinction between changing inlet forcing and validating all valley physics. The [Perdigão RANS study](https://wes.copernicus.org/articles/8/85/2023/) compared neutral solutions and measurements on ridges and inside a different valley. The [Perdigão terrain-resolution study](https://wes.copernicus.org/articles/5/1469/2020/) tested the sensitivity of recirculation to relief representation. Neither supplies a local correction coefficient for Dego.

## Query this conditional field

For a new pair of accepted hourly observations, give the start of the same hour at both stations as timezone-aware ISO timestamps, followed by speed in m/s and true wind-from bearing in degrees. The portable station query uses the Python standard library and the bundled results. It accepts a November UTC hour, joint NW directions in [292.5°, 337.5°), pass speed 2.8–9.8 m/s and Mazzucca speed 0.6–3.1 m/s. These are the observed per-station selection-period ranges in the chosen sector. Checks of these individual ranges do not establish coverage of every possible joint combination. Missing observations, other regimes or unsupported speeds require another method. Responses include the model field identity and its amplitude multiplier. All three station estimates share that field and the same multiplier. No emissions or concentrations are calculated.

```sh
python3 test_query.py
python3 query.py --cadibona 2026-11-04T14:00:00Z 6.3 315 --mazzucca 2026-11-04T15:00:00+01:00 1.5 313.6
```

With the reconstructed native Mazzucca case, append `--native-case runs/mazzucca --field-out november-wind.npz` to the query using the backend Python. This writes projected cell centres and east/grid-north/up velocity vectors for all 46,800 cells. It verifies the native velocity hash first. The filename must be new.

The stricter operational input checks retain 123 of the 133 common November hours at Dego (speed MAE 0.475 m/s and bias +0.111 m/s), 20 at Bergalli and 26 at Mombarcaro. Complete scores for these restricted subsets are in `supported_query_scores`. The two fields represent one joint NW regime in November, independent of the existing annual field selector.

In the public backend the November OMIRL captures can be obtained with `Climatology/extra_sources.py` and `BORMIDA_HISTORY_CACHE` pointing to the desired cache. The frozen OPAS file is distributed as `data/raw_data/1043.json`; the Piedmont station snapshots are in `data/raw_data/` and the terrain raster is in `data/processed_data/`. The private source directory names in the replay example can be replaced with this cache and the public OPAS path.
