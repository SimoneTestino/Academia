# A previous reading at the fourth mast

17 December 2026. Recorded after inspecting the 144-hour Mazzucca comparison, before computing the local update, its calm-hour behaviour, or retrieving a later OPAS snapshot. The period is already known to be difficult. This is diagnostic work on historical data, not a prospective trial.

## Question and limits

At the independent Mazzucca mast the wind that carried the tracer often failed to reproduce very low speeds. Test whether a preceding local observation adds physical information to the existing pressure-projected ICON field L. Compare its spatial reach at Dego, Cadibona, Savona and at the two hypothetical stack mouths. Keep the unaltered L result as the only geographically independent comparison at Mazzucca. No contemporary reading from any of the four verification sites is allowed into the model. The shifted analysis loses spatial independence at Mazzucca as soon as the preceding reading is used. It is an analysis of wind, without any revision to the six-day tracer simulations.

## Common hours

Use all previously reconstructed hourly intervals on 5–7 November 2026, 1–15 December and the six-day subset on 3–8 December. Retain the 9–13 December block separately from those six days. Also check any new later dates separately. Protect missing values, track coincident revisions and report every eligible test period, including failure. Read the validated OPAS channel at station 1043, with the original snapshot taking precedence for nonempty overlapping values. Assume local (CET) start labels, as previously. Also include a two-hour lag that remains in the past if the convention is off by an hour. Operational data latency is unknown. All clocks below refer to UTC. Do not synthesise missing targets or use future observations.

## Predeclared test

Use the L projection unchanged. Add one vector response centred at 1043 with the parent 4 km horizontal, 120 m terrain and 80 m vertical scales. Apply the same OpenFOAM pressure operator to two unit perturbations in geographic east and north. Fit only the innovation given by the previous wind minus the current model prediction at 1043, with the existing regularisation parameters 0.8 and 1.5 m/s. Solve the same quadratic penalised least squares as the pressure-aware assessment, using just these two components. Do not fit any coefficient or threshold against the target score. If the preceding speed is below 0.5 m/s, its direction is unresolved. The principal calculation uses the expectation under uniform directions, a zero vector. A diagnostic alternative keeps the previous scalar magnitude aligned with the unmodified model at that hour. Never impute an observed direction. Include the two-hour version of the principal calculation. Also show the one-hour scalar persistence benchmark.

Audit a conservative upper bound for divergence at all hours and run full direct OpenFOAM checks at 00 UTC on 5 November and 3, 5, 8 and 12 December. Require agreement within 0.00001 m/s for all four station vectors and both 60 m stack samples. Retain all other pressure controls. Prove that altering the four target observations at the current time cannot change the prior-only increment. Check correspondence with the archived local field used by the tracer. Keep a separate record of missing or suspect observations.

## Interpretation

Compare all methods on identical valid hours. Report normalised and absolute speed errors, bias, resolved directional errors on common support, individual pairs within 20%, calm hits, missed hours and false alarms. Split by local solar proxy (20–05 UTC inclusive versus the remaining hours), measured wind class, and persistence or transition of the previous calm state. Score the three original sites separately. A smaller mean error is insufficient if more false alarms appear or performance on another instrument deteriorates. Show the magnitude of the 60 m change at the stack as an experiment in influence, with no causal interpretation or inferred concentration change. No result here establishes the local flow in an unmonitored town.
