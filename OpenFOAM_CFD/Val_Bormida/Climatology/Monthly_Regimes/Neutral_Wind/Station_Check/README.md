# Checking wind speed at Dego–Girini

[Low-wind audit at Dego–Girini](Low_Wind_Audit/) examines the July 2024 change in reported speed, compares neighbouring stations and tests how the archived neutral fields perform during complete calm and ventilated nights. The package includes the underlying counts, plots and reproduction commands.


The target is the measured hourly horizontal mean speed at one station. Wind from the Colle di Cadibona helps estimate it at the **same hour**. The tests below use the regional OMIRL series at Dego–Girini (ME00338) and Colle di Cadibona (ME00200). The regional service gives UTC hourly intervals and quality flags. The shared parser retains accepted nonnegative speeds, including calms, verifies each CSV against its provider-extract receipt and pairs the two stations by UTC interval start. Magnitudes are evaluated in m/s.

## Study design

1. Reopen the [36 solved cases](../assets/index.json). Check each reported local and pass speed against the regional record actually used for that simulation, including all three July substitutions. The catalogue was selected using Dego wind classes. Its 36 unweighted cases describe model behaviour on those hours and cannot establish annual predictive performance.
2. Freeze the local scalar fit on 2021–2024. Exclude every original catalogue hour and every substitute from all training and independent test samples. The 39 unique excluded timestamps include incomplete originals, whereas the score for the catalogue uses only the 36 solved hours. Use the same paired observations when fitting the station transfer and the climatological reference.
3. For each of the eight 45-degree pass-wind sectors, the calm class (speed below 0.5 m/s), and the class with unavailable direction, divide UTC hours into four six-hour blocks. Fit local speed against simultaneous pass speed using least squares with an intercept, nonnegative slope and nonnegative output. Fit a separate line when a group has at least 30 training hours. Otherwise use the line fitted across all training hours. A constant predictor gives the mean training response. The two references are the unmodified pass speed and mean Dego speed for the same calendar month and UTC block estimated on the training cohort. Dego wind class is used only for scoring by regime. Neither Dego's contemporaneous speed nor its direction is an input to a prediction.
4. Evaluate these fixed procedures on 2025, excluding catalogue dates by **hour**, and on all available paired hours of November 2026. November lies outside both catalogue selection and fitting. Preserve the signed error (estimate minus observation), MAE, RMSE and counts of positive, negative and equal differences. Report separate results by observed Dego regime. Low sample counts in individual regimes limit the interpretation of class summaries. Consecutive weather hours are correlated and the scores are descriptive. No one-year or one-month result measures concentration, deposition, exposure or whole-valley wind accuracy.

## Replay

Use the [backend Python environment](../../../../README.md), including NumPy, Shapely, pyproj, certifi and Matplotlib. The authoring font is Latin Modern from TeX Live. From this directory:

```sh
export BORMIDA_HISTORY_CACHE="$PWD/omirl-cache"
python ../../../acquire.py --from-year 2021 --to-year 2025
python ../../../extra_sources.py
python evaluate.py "$BORMIDA_HISTORY_CACHE" comparison.json
python figure.py comparison.json figures
python verify.py comparison.json
```

The output preserves the exact input digests, the interval and sample count for each cohort, scores per period and regime, and the station/terrain sampling geometry. All individual OMIRL extracts stay in the local cache. The November scripts request the public regional service and may take time.

## Check against native OpenFOAM fields

Reproduce the 36 fields using the [parent workflow](../README.md). Run `python spatial_sampling.py ../runs spatial.json` then `python verify.py comparison.json --spatial spatial.json`. This checks the recorded SHA-256 of every final velocity field, the pass station/UTC/speed imposed at the inlet, and the nearest first-layer cell at Dego. The second sample interpolates **both horizontal components** at the station's projected point before taking the magnitude. Bilinear weights invert the four surrounding cell centres' actual horizontal coordinates at the same model layer, with back-projection within one micrometre.

At Dego the cell centre is 190.1 m from the monitoring site, and the smoothed model ground lies 28.95 m below the reported station elevation. At the pass these differences are 214.9 m and 64.52 m. The model samples 10 m above its own ground. The instrument mounting heights have not been independently established. The imposed neutral logarithmic profile assumes a 10 m reference and uniform 0.30 m roughness. A single observed pass wind prescribes the inflow boundaries. The solver reached its 1,300-iteration cap in every case. The test isolates one spatial sampling choice. Thermal stratification, near-ground shelter and how representative the pass is of boundary winds remain unresolved.

The local scalar fit is a simultaneous station estimate. It provides neither a corrected 3D vector field nor a physical basis for transporting a pollutant.

[Wind measurements across the valley, pass, coast and Piedmont (Italian)](wind-observations-it.md) give the station periods, instrument evidence and quality flags for a comparison across the two regions.

## Held-out station transfer

The [Dego–Girini station estimator](Station_Transfer/README.md) tests hourly local speed and direction using only the simultaneous pass wind and UTC time. January–October 2026 contributes 7,295 newly acquired paired hours. All parameters use the earlier 2021–2024 observations. The package includes a prediction command, fit, input hashes, held-out scores, regime-specific errors and independent numerical verification.
