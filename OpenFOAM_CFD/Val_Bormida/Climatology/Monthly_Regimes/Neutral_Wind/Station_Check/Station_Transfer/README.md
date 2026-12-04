# Station transfer at Dego–Girini

## Held-out evaluation

Estimate the simultaneous horizontal mean wind speed and horizontal velocity at Dego–Girini from the observed wind at Colle di Cadibona and UTC calendar time. This is a local observation-based model. A speed, date and direction supplied to it do not define flow over the surrounding terrain.

Training uses quality-accepted concurrent OMIRL series from 2021–2024. The dates of the original 36 regime representatives and all forcing replacements are excluded from training in full UTC days. The two evaluation years and all retained catalogue hours are excluded from training. Retrospective comparisons use the existing 2025 and November 2026 observations. January–October 2026 is the additional chronological test; its Dego observations have not been consulted to select this method. The same coefficients and basis apply to every evaluation cohort. No verification period is used to tune parameters.

The specification uses: a mean, daily Fourier harmonics 1 and 2, the first annual harmonic, daily–annual interactions, pass speed, the pass direction and pass horizontal components. Interactions allow the response at Dego to depend on time of day and season. Fixed ridge penalty 0.001 on variance-standardised columns. The three regressions estimate speed and the two horizontal velocity components. A final local wind vector uses the estimated nonnegative speed and the bearing of the predicted vector. Compare all methods on matched hours against the raw pass, a station climatology by month and six-hour UTC block, and the previous scalar transfer for speed. Include mean signed speed error, MAE, RMSE and vector errors. Report numbers for the 36 selected hours separately from the time-based tests. Compare negative and positive errors, include low-wind performance and high observed winds in the diagnostics. Scores describe a same-hour estimate conditional on the upstream measurement; a future forecast would need a weather forecast at the input.

## Why the original wind field is too fast at this station

The 36 selected solutions inherit a single pass wind as the inflow over a neutral, 500 m terrain mesh. Mean speeds at the pass, in the model at Dego and at the Dego instrument were 4.739, 4.182 and 1.581 m/s respectively. The excess at the inlet relative to the local observation is +3.158 m/s. The computed terrain response removes 0.557 m/s, leaving +2.601 m/s. The pass already exceeded the local measurement in 35 hours. This decomposition identifies where the discrepancy enters. It cannot apportion the residual between unresolved topography, stability, roughness and true wind variation across the boundaries. The [native-field sampling checks](../README.md) and [comparison with separate upstream observations](../November_Vectors/README.md) test some of these mechanisms. The pressure stopping criterion was unmet in all 36 runs.

## Results at the station

Positive signed bias means the estimated hourly speed exceeds the observation on average. Scalar errors use all paired hours, including calms. Vector comparisons require usable meteorological bearings and speeds of at least 0.5 m/s at both instruments. The wind vector returned to a caller combines the estimated scalar speed with the direction of the conditional fitted vector. The predictions use neither the contemporaneous Dego wind speed nor its bearing.

| Paired observations | Hours | Pass speed MAE | Historical Dego climatology MAE | Earlier scalar transfer MAE | New estimate MAE | New signed bias |
|---|---:|---:|---:|---:|---:|---:|
| 36 selected catalogue hours, diagnostic | 36 | 3.214 | 0.606 | 0.761 | 0.572 | +0.172 |
| 2025, excluding catalogue dates | 8,155 | 3.127 | 0.825 | 0.690 | 0.631 | −0.169 |
| Newly acquired January–October 2026 | 7,295 | 2.754 | 0.800 | 0.681 | 0.613 | −0.125 |
| November 2026, previously studied | 720 | 4.242 | 0.562 | 0.581 | 0.540 | −0.273 |

All speed quantities are in m/s. The native OpenFOAM solutions have MAE 2.662 m/s and bias +2.601 m/s on the selected 36 hours, including ten locally calm hours. All months combined are represented by 36 actual hourly intervals. The selection is unsuitable for estimating an annual MAE. Hours from the 2021–24 catalogue are retrospective checks with their entire dates withheld; 2025 and 2026 lie beyond the complete training interval. Scores of the original scalar procedure differ slightly from the earlier study because the current comparison excludes entire catalogue dates from training and 2025 evaluation, rather than individual catalogue hours. Training includes 33,897 speed pairs and 24,791 moving, direction-valid local observations.

January–October 2026 included 7,295 paired hours out of 7,296 possible. The new estimate beat historical month/time-of-day climatology by 0.187 m/s MAE on those matched hours. In a paired bootstrap with 3,000 draws over 44 calendar-week groups, the interval for new minus climatological MAE was [−0.223, −0.151] m/s. The residual signed bias interval was [−0.188, −0.063] m/s. These intervals describe variation among sampled weeks and do not account for between-year or station-location uncertainty.

On 6,589 January–October hours with valid moving winds at both sites, mean horizontal vector error was 1.489 m/s versus 1.755 for historical station climatology and 4.136 for the pass. Mean absolute directional error was still 53.74°. In the 765 hours when measured speed reached at least 4 m/s, signed bias was −1.23 m/s; in the 59 locally calm hours it was +0.85 m/s. With simultaneous upstream observations, this estimator reduces overall error at Dego. Weak and strong winds, and particularly wind direction, retain substantial uncertainty. Application to another station, the 3D terrain, or a transport calculation requires separate observational and physical tests.

## Reproduce

From this directory, provide the checked OMIRL archive described in the [historical wind workflow](../../../../README.md) and a Python environment with the backend dependencies. The two additional January–October files can be acquired directly from Regione Liguria. Public records can be revised; the dated result is bound to the exact CSV digests retained in the output. The [regional archive guide](https://www.arpal.liguria.it/tematiche/meteo/servizi-agli-utenti.html) identifies the instrument data service and requests attribution to ARPAL.

```sh
python capture.py /path/to/omirl_hourly_wind
python assess.py /path/to/omirl_hourly_wind --out /tmp/dego-review
python verify.py /path/to/omirl_hourly_wind --results /tmp/dego-review
python model.py 2026-10-10T12:00Z 4.5 315 --parameters /tmp/dego-review/parameters.json
```

The example supplies a hypothetical 4.5 m/s wind from 315° at the pass. It demonstrates the input convention. The standalone prediction command uses NumPy and the saved coefficients. The verifier reconstructs the feature expansion and all new-period vector errors independently by the law of cosines. [Machine-readable evaluation](scores.json) · [Fitted parameters](parameters.json).
