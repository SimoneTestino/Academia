# Monthly wind over the terrain under a neutral-atmosphere assumption

Each eligible observed weather record drives an independent, source-free OpenCFD v2512 steady RANS calculation over the same 30 × 30 km terrain. This single wind field is shared by the two candidate-area comparisons. The observed monthly regime and its frequency are selected at Dego–Girini. The simultaneous speed and bearing at the Colle di Cadibona are the imposed reference at the inflow. These two observations can differ substantially.

The atmospheric profile is dry and neutral, with a logarithmic inlet, uniform roughness 0.30 m and an assumed 10 m reference height. Monthly temperature and solar irradiance accompany each selected hour as observations. These surface data alone do not prescribe vertical stability, nocturnal cooling, inversion depth, ground heat flux or mixing height. The measured flow at a single mountain pass need not represent the free inflow across the domain boundary. A large mismatch during a calm valley hour has physical significance and is retained in the comparison. The magnitude of a modelled velocity is not a concentration or an exposure metric.

## Numerical experiment

The common terrain uses the frozen regional 100 m mosaic, smoothed on the computational grid. There are 60 × 60 × 13 cells, 500 m horizontal spacing and a first cell centre approximately 10 m above the model ground. The mesh top is at 2,400 m elevation. Cross-checks report source terrain hash, cell-to-sensor distance, model and reported terrain heights, normalized net boundary flux, residuals and change in the velocity vector across the last 100 solver iterations. See the [common terrain and wind scheme](../../../README.md).

The primary July hours include two missing pass speeds and one calm pass speed of 0.1 m/s. Each primary observation remains visible. For these three solutions the study uses the next eligible contemporaneous observation in the original ranking for the same month and Dego wind class. Each alternative is ranked second. Both the original selected hour and the actual forcing hour are recorded. Each completed row preserves the SHA-256 of the entire native velocity field, the observed wind, its matching model cell, and direct field-derived streamlines. Dego contributes to selection of the meteorological hours. Its local wind is withheld from the applied boundary values but this is not a random out-of-sample validation. Differences of bearing are reported only for non-calm winds. The station comparisons use horizontal wind magnitude; the colour along 3D streamlines uses the speed including all three components.

## Replay

From this directory, set `FOAM_BASHRC` and `WIND_PYTHON` as described at the backend root. `suite.py` defaults to two concurrent processes. The main suite used four workers on the project Mac. Allow approximately 1.3 GB of disk space for the native runs.

```sh
"$WIND_PYTHON" suite.py runs --workers 2
"$WIND_PYTHON" compare.py runs assets
```

A single calculation, for example the most frequent wind class for December, uses `./run.sh runs/M12-R1 12 1` from an empty destination. Recover a partially executed individual run by inspecting the solver logs and using a fresh destination. A complete run records its restart and numerical diagnostics. The reference summary is in [assets/index.json](assets/index.json). The original double-precision OpenFOAM field remains in the run directory and can be recreated. The compact visual geometry samples forty seconds between displayed points along a streamline, using four second-order midpoint substeps of ten seconds. These are geometric samples of a steady flow and do not show smoke.

## Check the selected hours against the original observations

[`verify_archived_wind.py`](verify_archived_wind.py) reconstructs the monthly selection directly from the 2021–2025 OMIRL hourly CSV exports. It uses Python 3.11 or later and the standard library. The time stamp is the **start of a one-hour interval in UTC**. Dego–Girini determines the weather class. Colle di Cadibona supplies the simultaneous mean speed (m/s) and the direction **from which** the wind blows, measured clockwise from true north. [Regional meteorological archive and time basis](https://www.regione.liguria.it/pec/26-servizi-online/14279-banca-dati-meteoclimatica.html)

From this directory, prepare the three inputs:

1. Collect the 10 annual wind CSVs and their matching JSON receipts with [`../../acquire.py`](../../acquire.py), selecting `--from-year 2021 --to-year 2025` and setting `BORMIDA_HISTORY_CACHE` to the desired directory. Run [`../acquire_weather.py`](../acquire_weather.py) with that directory as its argument to add the five Dego temperature and solar-radiation CSVs and receipts. These acquisition scripts require `certifi`. Each downloaded CSV is checked against its own receipt. A later regional revision may change the result of a replay.
2. Use the `runs` directory from the numerical replay above. Each of the 36 case directories must contain the local `input.json` and the ASCII OpenFOAM initial velocity file `0/U`. The verifier reads the inlet vectors and their velocity dimensions. It does not execute OpenFOAM.
3. Obtain `val-bormida-model-cases.json` from the [public study](https://colivingliguria.pages.dev/data/environment/val-bormida-model-cases.json) or [rebuild the catalogue from the published results](../../../Publications/README.md#reproduce-the-interactive-case-catalogue).

Pass each location explicitly. In this example `omirl-hourly`, `runs` and the catalogue are in the working directory.

```sh
python3 verify_archived_wind.py \
  --raw ./omirl-hourly \
  --cases ./runs \
  --catalogue ./val-bormida-model-cases.json \
  --output ./archived-wind-check.json
```

The report records the source hashes, both station readings for every applied hour, the original and applied UTC times, and the maximum angular error of the inlet vectors. For R44, all 36 selections match. Each of the three July substitutions uses the second-ranked candidate in the same Dego class. Cadibona had two missing primary hours and one calm primary hour (0.1 m/s). The selected classes represent 25,529 of the 40,326 classified hours and 43,824 calendar hours. This checks data provenance and the numerical wind convention. Predictive skill at independent stations is a separate question, examined in the [station comparison](Station_Check/README.md).

## Which wind station should drive the model?

The [paired inlet experiment](Inlet_Sensitivity/) compares the exposed Colle di Cadibona pass with the Cairo–Mazzucca valley reference on the same terrain. Two native OpenFOAM solutions are tested on later hours at Dego and two Piedmont stations. The November north-westerly estimate includes a direct-observation baseline and rejects inputs outside its tested conditions.
