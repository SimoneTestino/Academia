# Does the sheltered mast behave differently during radiative cooling?

Recorded on 17 December 2026 after the pressure-projection and previous-hour tests. Low speeds, the 68/144 six-day calm count and the failure to detect calm transitions are already known. This is an exploratory falsification test. The additional paired thermometry has not yet been compared with the wind at Mazzucca.

## Physical question

If local cooling helps separate surface winds in the valley from those above it, very weak flow should be more common when the upper location is warmer and on the nights of strongly divergent observations. The upper and lower thermometers are horizontally displaced. Even a strong relationship cannot demonstrate a vertical inversion at the anemometer. Alternative explanations include terrain shelter, obstacles, the spatial scale of the pressure projection and differing sensor responses. Field interventions would require a collocated vertical mast or profiler.

* Compare Montenotte Inferiore minus Ferrania, then Montenotte Inferiore minus Cairo separately. A positive measured contrast is an upper site warmer than the lower one. Do not remove the environmental lapse rate or fill gaps. Show each sign, including counts, mean speeds and calm proportions. Use calm below 0.5 m/s. Compare Dego, Cadibona and Mazzucca simultaneously. Retain every valid common UTC interval. Separate whole-period, day and night (20:00–06:00 UTC) statistics. Keep November, December, the six transport days and the four days after spin-up identifiable.
* Use the OPAS local standard time assumption. Repeat with the OPAS labels moved an hour either way on exactly common clocks. Quantify onset, recovery and runs of consecutive calm hours. Keep some complete nights with and without calm in the reporting rather than reporting best examples.
* For 3–8 December use the collocated surface speeds actually supplied by both pressure projections. Record their errors during different measured contrasts. Verify against the independent six-day scores. Also read the WRF modelled surface sensible heat flux, surface temperature, friction velocity and mixed-layer depth. Check how often modelled cooling (negative upward sensible heat flux) coincides with the measured winds and also how often it occurs without calm. Interpolate the archived instantaneous WRF fields spatially and average the two ends of each UTC hour. Keep the two physical locations and definitions distinct.

## Can one recognise a change of state?

Condition on the previous measured calm state at Mazzucca. Compare persistence with logistic models using only (a) the hour harmonics and simultaneous observed Dego and Cadibona speeds, (b) the same and two thermometer differences, (c) the same as a plus the previous Mazzucca speed and calm indicator, (d) all of these. These are point diagnostics using concurrent information, not forecasts or new input for the plume.

Fit on November 2026, evaluate once on the complete December record available through 15 December 22 UTC. Prevent cross-interval labels around midnight by using the intersection of exact UTC calendar support under the three clock assumptions. Fit only complete common records, report any losses. Standardise from the training set only, fix L2 regularisation at one with an unpenalised intercept, no balancing of classes and no threshold tuning. Fit the literal Bernoulli likelihood with analytic gradients. Report Brier loss, hits, misses, false alarms, episode transitions and day-by-day counts. Threshold 0.5 for all methods. Compare the gain from the thermal observations by UTC-day paired losses, without treating sequential hours as independent replicates. Repeat one-hour clock sensitivity separately. With few days, shifts of the observed calm distribution and non-independent checks, no acceptance claim is available.

## Literature context

[COLPEX](https://doi.org/10.1002/qj.2159) and the [Seefeld measurements](https://doi.org/10.1002/qj.4644) motivate this diagnostic. Neither is evidence that the same conditions occurred in this valley.
