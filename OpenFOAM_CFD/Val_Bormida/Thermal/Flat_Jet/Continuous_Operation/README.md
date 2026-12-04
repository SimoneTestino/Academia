# Ambient temperature at a continuous laboratory inlet

Three OpenCFD v2512 runs apply the same crosswind (0.7 m/s), vertical jet speed (1.5 m/s), square mouth (0.6 × 0.6 m), supply temperature (312 K) and dimensionless passive-marker inlet value (1). The independent variable is ambient air temperature. Each run uses buoyantBoussinesqPimpleFoam with scalarTransport, constant viscosity and Prandtl/Schmidt assumptions documented in the [base case](../README.md). For each ambient temperature, β = 1/Tₐ and the reference temperature matches the ambient. The largest relative thermal contrast is 18/294 = 0.0612.

The flat numerical laboratory is 18 × 6 × 12 m. Its uniform 0.30 m grid has 47,976 fluid cells. Two cells span each side of the mouth. The scalar is non-reactive, and the density law responds to temperature alone. Grid refinement at the mouth, time-step sensitivity and experimental validation would be needed to establish quantitative plume-rise accuracy. Airflow at a 12 m slip ceiling and an artificial outlet also limits extrapolation.

| Ambient K | Marker centroid height m | Thermal-excess centroid height m |
|---:|---:|---:|
| 294 | 4.833 | 4.845 |
| 300 | 4.528 | 4.538 |
| 306 | 4.175 | 4.184 |

The diagnostic is 5.4 m downstream of the mouth centre. It weights elevations in the two neighbouring cell columns equally in space and by their calculated scalar values. The cross-section centroid and the maximum concentration have different definitions.

The solver ran to 120 s with a continuously imposed inlet. To check whether the final picture is representative of the late interval we compared the native 3D fields at 90, 100, 110 and 120 s. All three 10 s comparisons in each run satisfy the declared tolerance of 2% for marker and thermal excess and 1% for velocity. The largest relative L1 change in marker was 0.0013%. Zero change at the saved numerical precision can also reflect solver tolerances. This test documents a late-time solution under fixed laboratory conditions. It does not establish a steady monthly atmosphere.

## Reproduce

Set `FOAM_BASHRC` to an OpenCFD v2512 installation containing the hotRoom tutorial. Run in fresh case directories. Python with NumPy exports the 3D arrays and checks the raw fields. Adding `--vdb` requires Python OpenVDB bindings.

```sh
./run.sh 294
./run.sh 300
./run.sh 306
python fields.py
python profiles.py
python fields.py --vdb
```

[Case generation](../case.py) · [Native-field extraction and diagnostics](fields.py) · [Results and hashes](assets/stability.json) · [3D field payload](assets/explorer.json). The web payload keeps every fluid cell at the native spacing. Values are encoded on common physical scales into 255 levels with a separate solid-cell marker. Native fields feed the optional OpenVDB export before quantisation. Both formats use consistent metre coordinates.

The [Italian](assets/height-it.svg) and [English](assets/height-en.svg) profiles use the native 120 s marker, each cell centre and equal cell volumes, with Latin Modern typography. [Plot generator](profiles.py) · [Shared font configuration](../../../Climatology/Monthly_Regimes/Refinement/plot_typography.py). Matplotlib and TeX Live with Latin Modern fonts are required to rebuild the vector figures. `--runs` selects a native case directory and `--output` selects the plot directory. At 5.4 m downstream of the outlet centre the profile generator checks the pooled centroid against the independent two-column diagnostic for each ambient temperature.
