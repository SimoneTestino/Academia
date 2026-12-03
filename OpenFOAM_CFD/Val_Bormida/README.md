# Val Bormida wind over terrain

This research backend reconstructs two source-free neutral wind scenarios over a 30 × 30 km terrain window in the upper Bormida Valley, Italy. It generates OpenFOAM v2512 case dictionaries, runs the installed solvers, extracts native cell velocities, and checks continuity, numerical sensitivity and station sampling. The public baseline contains a small terrain raster, selected observations and numerical reference outputs.

## Reproduce the baseline

Use Python 3.13 and the versions in `requirements.txt`. From this directory:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python verify.py
.venv/bin/python sources.py catalogue wind.sqlite
sqlite3 -header -column wind.sqlite 'select * from station_coverage;'
```

The offline check verifies the frozen hashes, 720 ARPAL wind observations, 237 independent Arpa Piemonte observations, two clock alignments, terrain extraction, and 1,350 reference model vectors. The SQLite view retains calm winds with missing direction among valid speeds. To fetch current data in a new directory, run `.venv/bin/python sources.py capture captures/new`. The ARPAL endpoint supplies OPAS station 1043, the Piemonte endpoints use codes 325, 116 and 127, and the Ligurian OMIRL endpoint supplies network short codes, station IDs, locations and reported timestamps. Current service windows change. Frozen inputs reproduce the November study.

## Run OpenFOAM

Install an OpenFOAM **OpenCFD v2512** distribution containing `blockMesh`, `checkMesh`, `simpleFoam`, `postProcess`, and the atmospheric models library. The Python process needs NumPy, SciPy, Rasterio and PyProj. Set `FOAM_BASHRC` to that installation’s `etc/bashrc`. For example:

```sh
export WIND_PYTHON="$PWD/.venv/bin/python"
export FOAM_BASHRC="/path/to/OpenFOAM-v2512/etc/bashrc"
./run_case.sh runs/NW_60 --n 60 --sector NW --iterations 1100
./continue_case.sh runs/NW_60
./run_case.sh runs/SE_60 --n 60 --sector SE --iterations 1100
./continue_case.sh runs/SE_60
"$WIND_PYTHON" analyse.py --partial
```

Each new case requires an empty directory. The continuation tightens the pressure solve and requests two more snapshots, spaced 100 iterations apart. `derived/wind-vectors.json` contains projected coordinates (EPSG:32632), local ground height, height above ground and all three velocity components in m/s. The three levels are about 10, 102.5 and 430 m above the model ground. Positive velocity is grid east, grid north and up. Meteorological bearings describe where the wind comes from. The solver transforms the measured bearing to the projected frame.

For the complete sensitivity suite run the following and apply `./continue_case.sh runs/CASE_NAME` to each case once, then run `"$WIND_PYTHON" analyse.py`:

```sh
./run_case.sh runs/NW_40_common --n 40 --sector NW --iterations 800
./run_case.sh runs/SE_40 --n 40 --sector SE --iterations 800
./run_case.sh runs/flat_NW_40 --n 40 --sector NW --flat --iterations 700
./run_case.sh runs/NW_z0_01 --n 60 --sector NW --z0 0.1 --iterations 1100
```

`independent.py` pairs observations using CET and UTC interpretations of the OPAS timestamps. It uses local model diagnostics if available, otherwise the reference diagnostics. Empty independent SE samples remain empty. Compare results with `reference/independent.json` and review sample displacement and AGL for each instrument. Full solver results can vary with platform and OpenFOAM builds. The reference report preserves build-specific native field hashes.

## What is supported by the evidence?

At Mazzucca, November 2026 has 720 hourly pairs. Above the inclusive 0.5 m/s threshold there are 393 NW and 50 SE hours. The median speeds of 1.7 and 1.8 m/s motivate the two inlets. The roughness is uniform at 0.3 m and the reference anemometer height is assumed to be 10 m. Actual instrument heights remain unconfirmed.

The 500 m horizontal mesh has 46,800 cells over 13 vertical layers. The final reference runs reached 1,300 iterations, with net relative boundary-flux imbalance at most 9.60 × 10⁻⁹. Pressure did not meet the 10⁻⁴ target. The two independent station comparisons have opposite signs for NW speed mismatch. Atmospheric stratification, thermal inversions, stack geometry and pollutant sources, chemistry, deposition and human exposure lie outside this wind experiment. The work is independent, exploratory and educational. It is not an impact assessment.

The [regional exploratory notice](https://www.arlir.liguria.it/images/AMMtrasp/avvisi/avviso_15_4_26.pdf) describes waste-treatment alternatives. Annual waste throughput is distinct from stack gas flow. The [EU BAT conclusions](https://eur-lex.europa.eu/eli/dec_impl/2019/2010/oj) use their own reference conditions and averaging periods. No operator-specific emissions are assumed here.

Simone Testino defined the research scope and reviewed the terrain geometry, with SKEC BIM. Design, implementation, drafting and executable checks were AI-assisted, including GPT‑6.2 Astra. Numerical checks document the results actually tested. Independent scientific review remains open. See [data attribution and terms](DATA-LICENCES.md).

## Separate convection exercise

The [thermal demonstration](thermal/README.md) reproduces warm air rising from a heated floor patch in a closed cavity. It contains original scripts to use an installed OpenFOAM tutorial, compact checks for three grids and optional Blender volume rendering. Its temperatures and coordinates belong to that cavity.

The [industrial reference stack](thermal/industrial_stack/) uses an equivalent circular outlet 60 m above ground, heated and isothermal variable-density OpenFOAM runs, and two spatial resolutions. It documents the physical scale and conditions behind the handbook’s near-field thermal section.

## Geographic data and 3D inputs

The [cartography module](geography/README.md) fetches public station and census inventories, selects the Bormida catchment, joins the official river records, triangulates mapped water polygons and prepares the georeferenced review terrain and Sentinel-2 texture. The provider feeds and the original project snapshot have separate verification paths.

The [display terrain and elevation checks](geography/terrain_relief/) reconstruct geometry for the public 3D viewer, compare both rendering profiles against their source grid and regenerate the lightweight downloadable landscape.

## Historical hourly winds

The [ARPAL climatology module](climatology/README.md) aggregates the 2021–2025 hourly observations at Dego–Girini and Colle di Cadibona. A held-out November 2026 comparison tests the two unchanged wind fields at these instruments using three explicit interpretations of the OPAS timestamps.

The [Cairo station comparisons](observations/cairo_stations) check whether the two transport grids contain the monitoring stations and reproduce the urban diesel mass comparisons from the original ISPRA workbook.

## Continuous laboratory source and monthly observations

- [Dilute gas transport in four wind and temperature cases](thermal/flat_jet/gas_transport/)
- [Controlled comparison of thermal buoyancy at the same inlet momentum](thermal/flat_jet/buoyancy_control/)
- [Three measured wind regimes per calendar month and their simultaneous weather](climatology/monthly_regimes/)

The monthly table contains observed input candidates. Laboratory fields and the two source-free November valley winds have their own distinct geometries, boundary conditions and reference periods.

The [continuous-inlet ambient-temperature sensitivity](thermal/flat_jet/continuous_operation/) holds the laboratory wind and inlet temperature fixed, exports three late-time native 3D fields, and reports convergence diagnostics.

The [36 monthly neutral wind calculations](climatology/monthly_regimes/neutral_wind) include observations paired to individual solutions, a clean-replay receipt and numerical verification. At Dego, the equally weighted selection has a mean absolute horizontal wind-speed difference of 2.66 m/s. All 36 retained cases reached the iteration cap before the specified pressure criterion.

The [report figure sources and reference results](publications) reproduce the LiDAR difference maps, monthly wind diagnostics and continuous-jet cross-sections as vector figures.

The [whole-basin wind diagnostic](geography/basin_flow) covers both hydrographic units at 500 m using a single vertically consistent DSM. The [50 km continuous tracer test](transport/far_field) independently checks three transverse grids against an analytical reference over flat ground.

## Comparisons with independent field measurements

The [Bolzano tracer replay](observations/bolzano_replay/) compares the observed ranks with a horizontal wind-based footprint, tests the influence of individual sites and independently checks the coefficients. The [surface wind comparison](observations/bolzano_weather_holdout/) withholds one station at a time and measures vector error against the remaining network. Both use the historical Bolzano experiment of 14 February 2017. The [atmospheric profiles](observations/bolzano_profiles/) retain the instrument-specific times and heights.

The [thermal-column benchmark](observations/bolzano_thermal_column/) tests the temperatures at withheld vertical levels against the archived radiometer profiles. The [sampling-window comparison](observations/bolzano_sampling_windows/) tests whether a prediction has the same physical quantity, spatial support and observation interval as an actual sample.
