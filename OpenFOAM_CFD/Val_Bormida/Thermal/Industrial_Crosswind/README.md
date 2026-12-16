# A heated industrial stack in crosswind

This steady OpenFOAM v2512 case resolves the flow of ordinary heated air around two buildings and a circular chimney on level ground. The three temperature surfaces in the [technical notebook](https://colivingliguria.pages.dev/library/environment/incinerator/handbook?lang=en#operation-explorer) come directly from the three-dimensional finite-volume field.

## Geometry and operating conditions

The [800 m domain study](../../Transport/Coastal_December/Transient/data/plane-flow.json) compares flux at the same physical heights 150 m downstream. See the [transfer into valley cells](../../Transport/Coastal_December/Transient/COUPLING.md) for the limits of this approximation.

The Bolzano operator reports a stack height of 60 m and a maximum building height of 48 m. The 48 m and 24 m halls have assumed footprints of 82 × 48 m and 30 × 48 m. Their placement and the second roof height are illustrative. No site plan for Ferrania or Cengio was used. [Operator’s technical sheet, page 2](https://www.eco-center.it/images/pdf/impianti/termovalorizzatore/page/eco-2204144-fly-scheda-tecnica-termovalorizzatore-bolzano-it-web-def.pdf#page=2)

The BTEX study reports nominal exhaust flow of 100,000 Nm³/h, an operating temperature near 140 °C and an exit velocity of 7.9 m/s during the first release. Treating the gas as air at the same moisture basis for conversion, with normal conditions of 273.15 K and 101,325 Pa and an isothermal hydrostatic ambient atmosphere at 283.15 K, gives 42.32 m³/s and an equivalent internal diameter of 2.612 m. The model omits the stack wall thickness. [Falocchi et al., §2.1 and Table 3](https://essd.copernicus.org/articles/12/277/2020/)

## Calculation and reproducibility

The Cartesian envelope is 940 × 540 × 300 m with body-fitted hexahedral blocks and a circular O-grid at the mouth. The inflow is uniform at 3 m/s, with 7% turbulence intensity and a 5 m mixing length. The mouth has 5% turbulence intensity. The ground, stack and halls are no-slip and adiabatic. The side and top boundaries allow tangential slip and the outlet uses hydrostatic static pressure. The calculation uses buoyantSimpleFoam, steady compressible RANS, ideal-gas density, sensible enthalpy, the standard k–ε closure, wall functions and first-order upwind transport.

With an OpenCFD v2512 shell, Python 3 and NumPy, run the following from the project directory (the public code is in `scripts/`). Use fresh case directories. Large field files remain in the local run directories.

```sh
python3 scripts/case.py build /tmp/stack-reference
bash scripts/run.sh /tmp/stack-reference
python3 scripts/export.py /tmp/stack-reference /tmp/stack-reference/output
python3 scripts/case.py build /tmp/stack-comparison --coarse
bash scripts/run.sh /tmp/stack-comparison
python3 scripts/export.py /tmp/stack-comparison /tmp/stack-comparison/output
```

OpenFOAM writes native meshes and fields at iterations 400 and 800. The sampling dictionary extracts the 16, 30 and 70 °C isosurfaces using isoSurfaceCell. The viewer quantises the mesh coordinates to decimetres and retains the native triangle connectivity. The numerical summaries use the unquantised vertices, identify the connected surface adjoining the stack for each elevation metric, record signed boundary fluxes in kg/s and report initial residuals of the last iteration. The steady iteration index is numerical and has no physical duration.

Inspect [the displayed grid](data/checks.json) and [the comparison grid](data/coarse-checks.json) for iteration drift, two-grid sensitivity and mass closure. A roof recirculation region is sensitive to building geometry, turbulence closure and inflow profile. The two-grid comparison is limited to this model. Species transport, deposition, local weather and ambient concentrations require separate data and validation.
