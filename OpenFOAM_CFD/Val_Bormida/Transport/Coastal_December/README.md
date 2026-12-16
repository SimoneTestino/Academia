# December tracer transport between Val Bormida and the coast

For the hourly extension, start with [twelve successive winds and two release sites](Transient/). The cases below provide the mesh, two reference hours and transfers against which the new calculations are checked.

How sensitive is the down-valley tracer distribution to the wind driving the calculation, and how much of the field lay outside the previous 30 km model? Two observed hours each drive a neutral station-forced solution and a separate solution with a spatially varying WRF wind. Each carrier transports the same continuous unit release at Ferrania and, separately, at Cengio. The 121 × 130 km mesh includes both complete 50 km circles, Savona and part of the Ligurian Sea.

An independent surface-wind check compares ICON-2I with WRF over the four December days and tests calm detection across all 720 hours of November at Dego, Cadibona and Savona. At Dego, four of 72 ICON calm alerts in November corresponded to observed calm hours. The regional tracer fields above retain their documented wind inputs. [December wind comparison](WRF/#a-second-meteorological-model-on-the-same-station-hours) · [November calm detection](WRF/#november-calm-detection-at-the-three-stations)

## Wind verification and four additional transport cases

The [station inventory](WRF/Network/) documents 19 Ligurian and 12 Piedmont wind stations within 50 km of either source. The [four-day surface analysis](WRF/#independent-surface-checks-at-19-ligurian-sites) distinguishes model error from sampling on the finer terrain grid. For the two selected hours the [third carrier](Conditioning/) adjusts WRF with neighbouring observations, holds out Dego, Cadibona and Savona together and recomputes conservative OpenFOAM fluxes. The new four tracer volumes supplement the eight reference runs. All twelve use the same terrain and source normalisation.

On the six withheld site-hours, the pooled speed error falls from 42.1% to 37.9% compared with projected WRF. No individual speed is within 20% of its observation after adjustment. At six external stations in Piedmont at 11 UTC on 8 December the adjusted field has a pooled error of 136.7%. The [3-D verification](Conditioning/data/network-check.json) and [external samples](WRF/Network/data/piemonte-check.json) are separate from the [96-hour diagnostics](WRF/data/surface-verification.json). The [interactive handbook](https://colivingliguria.pages.dev/library/environment/incinerator/handbook?lang=en#coastal-transport) pairs every tracer calculation with measurements at the three reserved stations.

## What the two reference calculations represent

| Quantity | Definition |
| --- | --- |
| Episodes | 5 December 2026 at 08:00 UTC and 8 December at 11:00 UTC. The [frozen station selection](../../Climatology/Monthly_Regimes/Neutral_Wind/Station_Check/Low_Wind_Audit/data/december-native-selection.json) gives the measured hour and forcing values. |
| Grid and terrain | 121 × 130 × 13 finite volumes, 1 km horizontal spacing, 4,000 m horizontal lid. Every second vertex of the [regional Copernicus GLO-90 surface](../../Geography/Basin_Flow/terrain.json) defines the terrain. The surface had already been smoothed at 400 m. The first nine layers reach 650 m above ground, and four more span the remaining height to the lid. UTM zone 32N coordinates range from 380,000 to 501,000 m east and 4,855,000 to 4,985,000 m north. |
| Station-forced carrier (`rans`) | A steady neutral OpenFOAM k–ε solution uses the simultaneous speed and bearing at Mazzucca as a domain-wide reference. A logarithmic inlet profile and uniform roughness length of 0.3 m follow the smaller control case. This includes the sea, where this choice limits the realism of the neutral reference. The horizontal lid has slip boundary conditions. |
| Meteorological carrier (`wrf`) | [UniParthenope WRF d02](WRF/) provides three spatial wind components, sampled at the beginning of each hour on a native grid of about 5 km. The extracted geographic east and north velocities are rotated into UTM coordinates, then interpolated vertically to the native CFD cell centres at corresponding heights above the terrain. For the 5,414 lowest centres slightly below 10 m AGL, the 10 m value is used. The largest adjustment of this height is 0.47 m. |
| Air continuity | The [projection](projection/terrainProject.C) calculates fluxes from the imported wind, solves a Poisson equation for a scalar potential, then subtracts the potential flux on native faces. The lateral and upper boundaries each hold the correction potential at zero and admit flow. The ground is impermeable up to numerical precision. Discrete face fluxes drive the scalar solve. Cell-centred wind includes the reconstructed flux correction. |
| Turbulent mixing | Each WRF carrier uses the same-hour neutral RANS eddy viscosity. The WRF source files used here supplied no exchange coefficient for the tracer. The regional calculation uses the molecular diffusivity 1.5 × 10⁻⁵ m²/s plus the local eddy viscosity divided by a turbulent Schmidt number of 0.7. WRF wind and RANS mixing together define this sensitivity experiment. |
| Release | The fixed [heated-stack reference profile](../December_Valley/data/stack-transfer.json) is measured 150 m downstream under a 3 m/s crosswind. The modelled mouth is at 60 m AGL, and the flux-weighted height at that section is 98.45 m. The local wind at the hypothetical stack orients the profile. The profile is conservatively distributed to adjacent cells. It remains fixed in all eight runs, so local plume rise and stack buoyancy do not evolve with regional weather. |
| Transport | Native OpenCFD v2512 scalar transport with conservative first-order upwind advection, corrected diffusive flux, zero incoming tracer, and zero normal gradient at the ground. A fixed wind persists to steady state. The saved iterations 60 and 120 measure numerical drift. Interpreting an observed hour as persistent for transport over tens of kilometres is an explicit assumption. The model does not resolve sub-kilometre plume filaments, deposition, chemistry or atmospheric evolution. |

## Computed regional fields

Each percentage uses the total steady tracer inventory inside the large grid for its own site, hour and carrier. The four WRF runs also admit exchange through the lid. On 8 December, upper-boundary flux is large and materially limits interpretation of the lateral footprint. [Paired cases and balances](data/summary.json)

| Date | Site | Inventory at ≥50 km, RANS | Inventory at ≥50 km, WRF | WRF net flux through lid, per unit release |
| --- | --- | ---: | ---: | ---: |
| 5 December | Ferrania | 27.67% | 18.54% | 0.48% |
| 5 December | Cengio | 32.61% | 24.39% | 1.15% |
| 8 December | Ferrania | 43.04% | 20.63% | 75.48% |
| 8 December | Cengio | 38.72% | 14.03% | 82.36% |

All eight native balances close to within 7.1 × 10⁻¹³ of unit release, and their accepted native fields contain zero negative cells. The maximum relative difference on recovering the column integrals from their compact volumes is below 10⁻⁸.

## Reading the fields

The [native diagnostics](data/) record signed outward boundary fluxes, inventory in distance bands from the hypothetical stack, wind input hashes, source normalisation and differences from the [30 km calculation](../December_Valley/). A radial inventory fraction answers what share of the tracer currently within the whole domain is in that band. A boundary flux fraction answers what share of the continuous unit release crosses that boundary in the steady solution. Those denominators describe different quantities. The nearest model edge is 55.11 km from Ferrania (east) and 57.00 km from Cengio (west), measured perpendicular to the corresponding edge. Inventory beyond 50 km includes the part of the computed domain outside the circle.

In each case `data/{day}-{site}-{method}.json` stores 15,730 column integrals in s/m². West-to-east is the inner index, and rows run south-to-north. The companion NPZ stores all 204,490 native cell values in s/m³ as float32, arranged `[south_to_north, west_to_east, bottom_to_top]`. The shared [mesh](data/mesh.npz) contains `x_m`, `y_m`, cell-centre `z_msl_m`, terrain vertices `ground_m`, and `thickness_m` exactly equal to native cell volume divided by the 1,000,000 m² footprint. Multiplication by this thickness followed by summation over the vertical index reproduces the column integral. The [native mesh receipt](data/mesh-check.json) gives the topology and coordinate hashes, mean and maximum non-orthogonality (3.63° and 24.35°) and maximum skewness (0.806). These fields are coefficients for an inert tracer with unit release.

For comparison on the original footprint, each four-cell group of the 500 m result is averaged over its 1 km square. The L¹ column difference and the ratio of integrated inventories use the original 30 km inventory as denominator. Besides the forcing, the regional run changes the mesh resolution, terrain representation, diffusion correction, lid and distance to the boundaries. The differences combine these effects.

The [diffusion check](data/diffusion-sensitivity.json) revisits a numerical undershoot in the Ferrania WRF run on 5 December. The full non-orthogonal correction gave negative values in 600 cells, equivalent to 3.24 × 10⁻⁹ of the domain inventory. Tightening the linear tolerance by two orders of magnitude did not reduce that negative inventory. Limiting the non-orthogonal diffusion correction to 0.5 removed all negative cells and changed the native field by 0.049% in volume-weighted L¹ relative to the original inventory. Omitting the non-orthogonal correction changed it by 0.092%. All eight accepted regional calculations use the same limited correction.

The four [station checks](data/) sample the horizontal wind in the lowest native cell-centre layer, bilinearly interpolated in space. Directions are meteorological bearings clockwise from true north and are scored when both speeds reach 0.5 m/s. The reported Dego and Cadibona station elevations are 450 and 385 m; the interpolated terrain at those points is 432 and 298 m. The coastal grid gives 16 m at Savona Istituto Nautico versus the reported 24 m. The height of the wind instrument above those reference elevations remains unknown. Differences in the [raw WRF terrain and wind](WRF/data/support-check.json) persist before the projection. The two CFD samples alone do not establish annual performance. [Regional station sheets](../../Climatology/Monthly_Regimes/Neutral_Wind/Station_Check/Low_Wind_Audit/data/raw-audit.json)

| Hour and station | Observed speed and bearing | Station-driven RANS | Projected WRF |
| --- | ---: | ---: | ---: |
| 5 December, Dego | 0.80 m/s · 90° | 0.91 m/s · 322° | 1.26 m/s · 331° |
| 5 December, Savona | 2.60 m/s · 315° | 0.73 m/s · 325° | 4.36 m/s · 337° |
| 8 December, Dego | 3.40 m/s · 113° | 4.00 m/s · 142° | 5.27 m/s · 162° |
| 8 December, Savona | 2.20 m/s · 90° | 3.81 m/s · 146° | 1.50 m/s · 65° |

On 5 December the regional RANS roughly reproduces the speed at Dego but misses the bearing by 128°, nearly the same directional error as the smaller terrain calculation. On 8 December the regional RANS has the smaller bearing error at Dego and WRF has the smaller bearing error at Savona. At 1,300 iterations the RANS peak initial pressure residuals were 0.00431 and 0.00276; the unweighted RMS cell velocity changes over the final 100 iterations were 0.000025 and 0.000106 m/s. The pressure stopping target remained unmet. Conservation checks establish numerical balance for the paired tracer experiments. Forecast skill and pollution impacts at individual receptors still require independent evaluation. [Computed station checks](data/8-rans-stations.json) · [Four-day WRF verification](WRF/data/station-scores.json)

## Sensitivity to exchange through the 4 km lid

The 8 December result depends strongly on how the steady transport calculation exchanges tracer with air above its lid. To isolate the effect, the [native solver](../December_Valley/solver/valleyTransport.C) sets the diffusive face coefficient to zero only on the top boundary. Upwind advection stays open, incoming air carries zero tracer, and the original wind, eddy viscosity, source, mesh and lateral conditions are retained. The control with the same face formulation and full lid diffusivity reproduces the original Ferrania columns exactly. Both zero-diffusion solves conserve the normalised source to within 2 × 10⁻¹⁴. [Boundary sensitivity and profiles](data/lid-check.json)

| 8 December | Original top flux, advection + diffusion | Top flux with zero lid diffusion | Change in total inventory | Sea share, original → variant |
| --- | ---: | ---: | ---: | ---: |
| Ferrania | 8.29% + 67.19% | 19.31% | +56.25% | 4.06% → 21.86% |
| Cengio | 10.00% + 72.35% | 24.95% | +57.12% | 2.84% → 18.22% |

Percentages of top flux use the unit source rate as denominator. Sea shares use each run’s own in-domain inventory. The original lid loses tracer by diffusion on faces where the wind actually enters: the prescribed concentration is zero there, and diffusion carries tracer out across that gradient. On 5 December, the total lid loss is 0.48% from Ferrania and 1.15% from Cengio. The 8 December diffusivity is larger: in the highest layer the domain-wide median RANS eddy viscosity rises from 73.5 to 336.4 m²/s between the two hours. Both the vertical distribution and the boundaries differ in their effects across the episodes. Interior layer fluxes are signed upward through the terrain-following faces, so they also reflect terrain slope. The [full profiles](data/lid-check.json) give the native advection and diffusion contribution across every layer interface and the lid.

For Ferrania on 5 December, the same change moves the sea share from 73.080% to 73.116%, the coastal land share from 12.882% to 12.867%, and the share in the original 30 km square from 9.967% to 9.952%. The L¹ column change is 0.147% of the original regional inventory. The signed south outflow rises to 99.805% of the unit release; the lid accounts for 0.188%. At the lowest station cells, the absolute coefficient changes are 7.96 × 10⁻³¹ s/m³ at Mazzucca, 1.56 × 10⁻²³ at Bragno, 7.64 × 10⁻³² at Villa Sanguinetti and 1.00 × 10⁻²⁰ at Savona Istituto Nautico. Both sides of those differences come from full-precision native fields. This single sensitivity preserves the coastal footprint under the assumed 5 December WRF wind; the wind-direction discrepancy at Dego still limits interpretation.

At the three Cairo station cells, suppressing lid diffusion increases the Ferrania coefficients by 0.26–0.54%. For Cengio the baseline coefficients are much smaller (4.75–5.90 × 10⁻¹⁰ s/m³), and rise to 1.26–1.39 × 10⁻⁹ s/m³. The numerical experiment diagnoses sensitivity to the upper boundary. Neither closure has an independent measurement of the actual tracer exchange across that altitude.

The [source NetCDF headers](data/native-w-attributes.json) identify W as the vertically staggered z component in m/s. A second interpolation starts directly from its geopotential face heights and original vertical velocities at the surrounding WRF vertices. All top-cell centres and the physical lid are bracketed by the native heights. RMS discrepancies between the direct and staged interpolations at the highest CFD centres are 0.00325 and 0.00319 m/s. The actual boundary uses zero normal gradient of the input wind, so its initial normal velocity comes from centres between 3,464 and 3,844 m above sea level. The continuity projection subsequently alters the velocity corresponding to the top face flux by 0.055 and 0.187 m/s RMS. The lid is therefore a numerical boundary with model-dependent exchange. [WRF variable definitions](https://www2.mmm.ucar.edu/wrf/site/users_guide/output_variables.html)

## Reproduction

Use an OpenCFD v2512 shell and the [pinned Python dependencies](../../scripts/requirements.txt). Obtain the two WRF NPZ extracts using the [provider and extraction record](WRF/). Start a Bash shell in this directory. The working directory must be new. A single shared native mesh services every case.

```bash
project=$(cd ../.. && pwd)
(cd projection && wmake)
(cd ../December_Valley/solver && wmake)
export PATH="$FOAM_USER_APPBIN:$PATH"
bash scripts/replay.sh "$project" /path/to/wrf-extracts /path/to/new-work /path/to/output
```

The [release check](scripts/check_release.py) runs without OpenFOAM on the published numerical outputs:

```bash
python3 scripts/check_release.py data
```

To reproduce the diffusion sensitivity after the native replay, run:

```bash
python3 scripts/diffusion_sensitivity.py "$project" /path/to/new-work /path/to/output/diffusion-sensitivity.json --solve
```

In the same native working directory, reproduce all three zero-diffusion runs (Ferrania on 5 December and both sites on 8 December), the 8 December Ferrania unit-coefficient control, and the vertical wind and flux audit:

```bash
python3 scripts/lid_check.py "$project" /path/to/new-work /path/to/output /path/to/output/lid-check.json --solve
```

To regenerate the reader fields and the Italian and English figures, run from this directory. The reader writes its display encoding and shoreline audit to the numerical output directory. The figures use Matplotlib, and the shoreline reader uses Pillow and SciPy.

```bash
python3 scripts/reader_fields.py data data/marine-mask.png ../December_Valley/data
python3 scripts/check_reader.py data
python3 scripts/coastal_figure.py data data/marine-mask.png /path/to/figures
```

The [shoreline audit](data/shoreline-check.json) gives the fractions of column inventory over the sea and within the terrestrial coastal strip. It also samples the first model layer at the Cairo air-quality station coordinates and reports the range across the neighbouring cells. The [boundary audit](data/edge-flux.json) separately locates positive outward tracer flux on the four lateral boundaries using the fraction of each boundary cell edge over water. Its denominator excludes flow through the lid. To reproduce it from the eight finished native solves:

```bash
python3 scripts/edge_flux.py /path/to/new-work data/marine-mask.png ../December_Valley/scripts /path/to/output --all
```

The [coastal distance distribution](data/coastal-distance.json) gives straight-line distances from the hypothetical stack to cell centres, weighted by vertically integrated tracer over land within 5 km of the sea. For Ferrania on 5 December under WRF, the 10th, 50th and 90th percentiles are 10.3, 16.4 and 35.9 km. This distribution describes the 12.88% of in-domain suspended tracer within that terrestrial strip. It is not a travel distance along a wind trajectory. Quantiles are omitted when that strip accounts for less than 0.1% of the domain inventory. To regenerate all eight records, run `python3 scripts/coastal_distance.py data data/marine-mask.png`.

The [mask record](data/marine-mask.json) identifies the ESA WorldCover 2021 water class (CC BY 4.0, contains modified Copernicus Sentinel data processed by the ESA WorldCover consortium) and public-domain Natural Earth marine polygons outside classified coverage. A four-connected sea component defines the offshore mask. The [OpenVDB exporter](scripts/volume.py) provides `export_volume(results, key, destination)` for a Python interpreter with OpenVDB bindings. It checks column integrals against the native values before writing and reads back the physical grid.

The field digests identify the accepted run. Different compiler and solver builds can vary at floating-point precision. Compare the integral diagnostics and station samples when repeating a run. The two native C++ solvers carry GPL-3.0-or-later. See the [project code licence](../../LICENCE-CODE) and [input data terms](../../DATA-LICENCES.md).
