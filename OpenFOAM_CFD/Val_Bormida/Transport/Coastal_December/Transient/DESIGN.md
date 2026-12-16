# Two evolving wind episodes

We compare what happens to a continuously emitted passive tracer in the same 121 × 130 km domain when the wind changes each hour or is held fixed. This is a retrospective sensitivity experiment. The two central hours are inherited from the earlier study and are not a representative sample of December. The release sites are alternatives. No regional concentration has been measured from either hypothetical plant.

## Time and location

* Keep both sites, all twelve consecutive hours on 5 December 2026 from 02 to 14 UTC and on 8 December from 05 to 17 UTC. The final hour in each range is exclusive. No favourable snapshots or receptor values are selected after looking at the results.
* Hold out Dego–Girini, Colle di Cadibona and Savona–Istituto Nautico from every local observation correction. Check the reconstructed wind nearest 10 m above the model ground at the station coordinates. Use the same times and stations for all carriers. Report absolute errors, signed errors, normalised absolute error, calm counts, direction error on common resolved vectors and location-specific losses. The internal goal of 20% for speed is not an uncertainty range for a plume.
* Use conservative face fluxes and advect the concentration from the preceding hour. For the main tracer account, tag just the material emitted in the stated time window. Initial tagged mass is zero. This does not model plant startup or a cold furnace. In a separate sensitivity initialise with the old central-hour stationary inventory. That inventory is a numerical control and is not the measured history of the air.

## Comparisons

1. Compare a frozen central-hour WRF field corrected with nearby stations with the hourly sequence using the same correction. Use the same reference heat-transfer plane, source, eddy viscosity, boundary conditions and prescribed unit rate for both. Then test the valley anchor, ICON at the surface and vertically resolved ICON as alternative hourly carriers. No carrier wins by matching the desired plume direction. All alternatives share the same regional geometry and turbulence field.
2. Report how many of every 100 units released during each 12-hour window remain above inland terrain, the land up to 5 km from the coast, the sea, or have exited through lateral and upper faces. Integrate flux over time, including re-entry if present. Also report the fraction of the **remaining** inventory beyond 10 and 50 km and the unnormalised time series. The two denominators answer different questions. Model lid loss is a boundary effect. An airborne column is neither deposition nor personal exposure.
3. Keep all three air-monitoring locations and their 3 × 3 near-ground cell neighbourhoods. Show the unit response and sensitivity. A passive scalar with no reaction or deposition does not give a pollutant forecast.
4. Test halving the time step for the evolving and fixed references, varying the turbulent Schmidt number from 0.7 to 1, and removing diffusive exchange at the upper face with advection unchanged. Keep the numerical screening thresholds in the solver and ledger independent of station error.
5. Separately test changing the transfer plane with the wind at stack height. Compare the finite-height thermal domain and a higher lid before accepting profiles. Use a flux-weighted interpolation only between tested, converged solutions. Identify uncovered intervals. No arbitrary rescaling of the tracer, wind or measured concentrations.

This design is recorded during development after inspecting the wind scores and first 5 December integrations. It is not a prospective, independently registered trial. The earlier dated meteorological plans govern the station checks.
