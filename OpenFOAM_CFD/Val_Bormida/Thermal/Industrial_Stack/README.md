# A continuous jet at industrial stack height

This near-field heat-transfer case uses the scale of the Bolzano waste-to-energy plant. The stack is 60 m above ground. Falocchi et al. report a nominal discharge of approximately 100,000 Nm³/h and exit speeds of 7.9 and 7.8 m/s at 140 °C in two experiments. The reference case uses 7.9 m/s. The plant in the paper has a maximum treatment capacity of 130,000 t/year. The Ligurian procurement notice requires at least 220,000 t/year. There is no proportional scaling from waste throughput to gas discharge. [Bolzano study, §2.1 and Table 3](https://essd.copernicus.org/articles/12/277/2020/) · [Ligurian notice](https://www.arlir.liguria.it/images/AMMtrasp/avvisi/avviso_15_4_26.pdf#page=6) · [Regional feasibility study, pp. 27 and 77](https://www.arlir.liguria.it/components/com_publiccompetitions/includes/download.php?id=7802%3Astudio-rina.pdf#page=77)

## Outlet and atmosphere

The equivalent circular outlet follows from continuity. The reference calculation assumes the same water basis for normal and actual volumes, a normal state of 273.15 K and 101,325 Pa, and an isothermal 10 °C ambient atmosphere with 101,325 Pa at ground level. At the stack lip the ambient pressure is 100,594 Pa. The nominal discharge is then 42.32 m³/s at the outlet, giving an equivalent diameter of 2.612 m. This is a geometric inference conditional on those reference states. Actual humidity, measured diameter and site operating data would be needed to specify the plant exhaust accurately.

OpenCFD OpenFOAM v2512 solves variable-density buoyant flow of an air surrogate with constant specific heat and dynamic viscosity using buoyantPimpleFoam and standard k–ε turbulence closure. Density follows the ideal gas law. A four-degree wedge represents an axisymmetric stack in initially quiescent air, with no-slip adiabatic stack and ground. The circular pipe wall is treated as thin. The open lateral and upper boundaries impose the height-dependent ambient static pressure and admit incoming ambient air. The source operates continuously. Weather, buildings, complex terrain, gas composition, reactions, particles and deposition fall outside this reference case. It supplies thermal fields near the outlet, without site concentrations or a prediction of plume touchdown.

## Reproduce

Source an OpenCFD v2512 environment. Give each run a fresh destination. The generator needs the Python standard library. The checker uses NumPy. The optional profiles use Matplotlib, TeX Live’s Latin Modern OpenType fonts and kpsewhich on PATH. The reference build used NumPy 2.5.5 and Matplotlib 3.11.2. The optional Blender scene uses the Blender version identified in the scene source.

```sh
python case.py /path/to/cases/coarse --radial-cells 5 --duration 100
python case.py /path/to/cases/fine --radial-cells 8 --duration 100
python case.py /path/to/cases/isothermal --radial-cells 8 --duration 100 --isothermal
python evaluate.py /path/to/cases/coarse /path/to/cases/fine /path/to/cases/isothermal /path/to/processed_data
python figure.py /path/to/cases/coarse /path/to/cases/fine /path/to/cases/isothermal /path/to/processed_data
```

All three meshes passed checkMesh. The heated cases contain 3,050 and 7,808 cells, including five and eight across the outlet radius. The control keeps the geometry and exit velocity of the finer mesh and sets the outlet to the ambient 10 °C. Gas mass flow therefore differs between the heated and isothermal cases. The exported JSON retains native cell centres, node radii and heights, a mask for the solid, temperature in °C and the vertical velocity component in m/s. The 3D handbook view revolves the meridional geometry. Adjacent azimuths share the same solution. There are no independent data at different bearings.

The checker writes `field.json` (heated fine mesh), `field-coarse.json` (heated coarse mesh) and `field-isothermal.json` (fine isothermal control). Each file reports the outlet temperature read from that case’s boundary dictionary. The final profiles at 65, 70, 80 and 100 m above ground are in `verification.json`. To compare profiles at the same height, select the same entry in `sample_z_agl_m` for each case. Its near-axis sampling radius varies with the mesh.

## Read the result

| Height above ground | Distance above lip | Heated, base mesh | Heated, finer mesh | Isothermal, finer mesh |
| ---: | ---: | ---: | ---: | ---: |
| 65 m | 5 m | 139.5 °C | 139.9 °C | 9.9 °C |
| 70 m | 10 m | 135.1 °C | 138.7 °C | 9.9 °C |
| 80 m | 20 m | 78.3 °C | 82.2 °C | 9.8 °C |
| 100 m | 40 m | 34.0 °C | 34.1 °C | 9.7 °C |

The values are interpolated vertically on each mesh’s innermost ring of cell centres. At 80 m above ground the two heated grids differ by 3.87 °C, while the finer-grid result changes by −0.13 °C from 75 to 100 s. These two meshes measure numerical sensitivity. They do not establish grid independence. On the finer heated mesh the numerical outlet mass flow agrees with the ideal-gas reference (including the straight chord of the numerical wedge) to about 0.0022%. Accounting for storage over 75–100 s brings the endpoint-trapezoid mass imbalance to approximately 0.005% of inlet flow. This is a late-window integral diagnostic using two saved snapshots. Its precision also depends on the time quadrature. See the [complete numerical reference](reference.json).

The simulation tests a continuously heated outlet in calm air. No observed temperature transect or plume trajectory was used to validate this field. Transfer to Ferrania or Cengio requires the actual outlet geometry and operating data, atmospheric profiles, terrain and building effects, and comparison with independent measurements at the same time and height.

## Inspect the three-dimensional field

Open [industrial-stack.blend](industrial-stack.blend) in Blender 5.2.1 to inspect the two-dimensional meridional solution and its axisymmetric reconstruction in three dimensions. The mesh contains the native cell temperatures and vertical speeds. The volumetric display samples the reconstructed temperature at 1 m spacing. Resolution in the volume is a display setting. It does not add solver cells or atmospheric observations.

To rebuild the scene from the fine-mesh export, run these commands from this directory after the numerical replay above, using the path to its generated `field.json`:

```sh
blender -b -t 2 -P build_blender.py -- /path/to/processed_data/field.json industrial-stack.blend
blender -b -t 2 industrial-stack.blend -P build_blender.py -- --verify /path/to/processed_data/field.json
```

## Independent check of the operating day

The `check_operating_day.py` script reconciles the tabulated and original editions of the Bolzano stack operating record. Run `python3 check_operating_day.py /path/to/series.zip /path/to/original.zip` with the two archives from the BTEX collection. Midnight is the end of the preceding half-hour. The script checks agreement of timestamp, discharge, temperature and reliability between both editions, then averages the 48 intervals covering 14 February 2017 local time. This gives a check of the nominal thermal inputs distinct from testing atmospheric dispersion. Download the source records under their stated CC BY-NC 4.0 licence. [Falocchi et al., stack operating record](https://doi.org/10.1594/PANGAEA.898756) · [BTEX collection](https://doi.org/10.1594/PANGAEA.898761)
