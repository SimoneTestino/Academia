# Measured thermal contrasts and local calm

Exploratory test specified on 17 December 2026 after the year-long ICON comparison and the additional projection periods. Earlier studies of January 2024 and November 2026 had already examined four thermometers. Their daily weather changes suggest checking whether near-surface thermal contrasts add information to a model which currently uses pressure-level temperatures. There is no independent tower profile in this test.

## Data

Use only provider-valid hourly temperatures in the Ligurian regional archive. Include Ferrania (ME00325), Cairo Montenotte (ME00077), Montenotte Inferiore (ME00075) and Monte Settepani (ME00214). Match entire UTC intervals. Compute the simultaneous differences Montenotte minus Ferrania, Montenotte minus Cairo, Cairo minus Ferrania and Settepani minus Ferrania. These are measurements in different places and cannot establish a vertical inversion over Dego. Keep missing values missing. Require independent overlap checks on previously archived November readings. Preserve every wind observation and every comparison from the fixed annual panel.

## One change at a time

Evaluate the same fixed LightGBM model and rolling training dates as in the annual test. Use exactly the same hourly target and rules for missing or unresolved wind. Withhold the three current primary winds together. Compare the original specification, adding measured temperature context only, an alternative with temporal context only and the two changes together. Report matched hours with full thermal data separately. Analyse December 2025 through November 2026 and 1–15 December 2026 separately. Include the historical model without any local wind, the estimate with one hour of lag and direct persistence. No other local wind lag is permitted in the controls.

* Thermal context adds four temperatures, the four stated differences, and their changes since three hours earlier. The readings in a given hour are available only after it ends. This is observation-assisted reconstruction.
* Temporal context adds the previous two, three and six hourly scalar speeds and their east and north components, plus the preceding six-hour mean, sample deviation and net scalar change. Check with artificial perturbations that no current or future local wind enters a feature. Only observed previous hours are used.
* Keep the existing speed and direction objectives. Compare normalised absolute, signed, vector and angular errors, the number of positive speeds within ±20% and the full calm contingency. Count false alarms along with detections. Compute paired intervals from whole UTC days. No threshold is fitted to the test observations. Retain failures.
* Show how often the upper site is warmer for the same hours observed at Dego, stratifying by season and clock window as well as local speed. Compare simultaneous and offset controls on common support. Use observation counts, not a significance claim. Night is the earlier fixed 20–06 UTC window.
* Any claim of robust improvement requires lower speed, vector and common-direction errors without worse calm recall or more false calm alerts at each of the three instruments in both periods. Do not substitute any estimate for a three-dimensional wind field on the basis of point performance.
