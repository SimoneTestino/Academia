# Terrain tracer at the three Cairo monitoring stations

This package reports how two hypothetical siting alternatives compare across monitoring stations when the meteorological sample and release convention are held fixed. The output is a passive transfer coefficient, expressed in s/m³. It describes a numerical response per unit continuous mass flow. A measured concentration, an emission limit at a stack and a computed transfer coefficient have different units, averaging windows and interpretations.

## Monthly and period statistics

The [data](station-summary.json) contain the two alternatives and the three public Cairo receptors at Bragno, Mazzucca and Villa Sanguinetti. Each calendar month has three observed wind classes, identified from the [2021–2025 catalogue](../../Climatology/Monthly_Regimes). Each class is represented by one solved hour. For each alternative, the monthly mean weights its three coefficients by the number of classified hours belonging to each class. The period mean weights the twelve monthly results by represented hours. Of 43,824 calendar hours, 40,326 were classified, and 25,529 belong to the classes represented here. The other hours have no weight in these conditional means. The two independent wind inputs from Mazzucca were additional sensitivity calculations and do not enter these averages.

## Numerical interpretation

A steady conservative finite-volume balance transports a passive scalar using the saved face fluxes and eddy viscosity of the terrain-following OpenFOAM wind calculation. The grid has 60 × 60 × 13 cells over 30 × 30 km. The effective source height is assumed to be 80 m above the local model ground. The comparison samples the first model layer, approximately 10 m above that ground. Molecular diffusivity is 1.5 × 10⁻⁵ m²/s and the turbulent Schmidt number is 0.7. Face transport uses donor-cell advection and two-point diffusion. The unresolved stack jet, atmospheric stratification, chemical conversion, deposition and building wakes limit a site-specific physical interpretation.

The study ran 76 steady fields. The [checks](numerical-checks.json) include exact one-dimensional advection and diffusion examples, outlet mass balance, reversed advection, a zero source and linearity. Three wind conditions were also tested at different effective heights and turbulent diffusivities. In one comparison at Bragno, a refined mesh with 374,400 cells and an equivalent sampling height changed the coefficient by a factor of 14.55. The 36 source-free monthly wind calculations overestimated the wind at Dego–Girini by 2.60 m/s on average. These checks do not establish numerical or observational accuracy sufficient for a future station reading. See the [independent wind checks](../../Climatology/Monthly_Regimes/Neutral_Wind/Station_Check) and the [full-scale reference stack in calm air](../../Thermal/Industrial_Stack).

The [analogue plant catalogue](../../Observations/Stack_Scenarios) reports documented emissions at the stack separately. Nitrogen oxides expressed as NO₂ are an aggregate. Total dust is not an ambient PM₁₀ or PM₂.₅ measurement.

## Reproduce the published period statistics

Run `python3 verify_summary.py` from this folder. This uses the Python standard library and checks the published twelve monthly coefficients, their coverage and all six station-by-alternative period means. The published file stores aggregated results. This check reproduces the aggregation, while the independent solver checks are reported separately.

Run `python3 verify_tube.py` for the one-dimensional numerical check. It compares a tridiagonal finite-volume solution with the exact discrete profile for both flow directions, three diffusivities and three source rates, including shutdown.
