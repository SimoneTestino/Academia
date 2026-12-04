# Three-dimensional grid sensitivity of the neutral valley wind

The OpenCFD v2512 steady RANS calculation repeats the 10 January 2022, 16 UTC representative hour (M01-R1). Observed wind at Colle di Cadibona was 4.3 m/s from 315°. The domain is a 30 km square in EPSG:32632, from E425000 N4906000, capped at 2,400 m elevation. Roughness is 0.30 m and the reference anemometer height is assumed to be 10 m above ground. Both cases solve dry, neutral, mechanically forced wind, using the same turbulence closure, numerical schemes and boundary profile. The study contains no emission source.

| Quantity | Coarse | Refined |
|---|---:|---:|
| Horizontal spacing | 500 m | 250 m |
| Grid | 60 × 60 × 13 | 120 × 120 × 26 |
| Cells | 46,800 | 374,400 |
| First-layer centre AGL | ≈10 m | ≈5 m |
| Final saved SIMPLE iteration | 1,300 | 1,100 after initialisation from the coarse run |
| Final initial pressure residual | 0.002216 | 0.000679 |
| RMS vector change over last 100 iterations | 0.0000708 m/s | 0.00000554 m/s |
| Relative net boundary volume flux | 8.92 × 10⁻¹⁰ | 2.22 × 10⁻¹⁰ |
| Dego, nearest horizontal cell at 10 m AGL | 3.987 m/s | 3.774 m/s |
| Dego, bilinear to instrument coordinates at 10 m AGL | 4.009 m/s | 3.809 m/s |

The Dego instrument reported 2.0 m/s. Its observations helped select the representative hour. Only the pass wind was imposed. Instrument exposure and observation height were not independently verified. Domain pressure residuals exceeded 0.0001 on both meshes. The 250 m calculation ran for 321 s of reported solver clock time on four MPI ranks (approximately 323 wall-clock seconds around the launch). Both native meshes passed `checkMesh`.

The refined grid bisects all three axes. Bilinear subdivision of the coarse topographic surface retains its source and original smoothing. The fine mesh supplies finer physical discretisation over the same relief. The coarse 1,300-iteration native fields initialise the refined solve through trilinear interpolation in common grid coordinates. The initial conditions are written separately from the finely sampled boundary profiles. The tightened pressure tolerance and solver controls match the coarse continuation. Two saved snapshots of the refined run permit an explicit drift test.

The horizontal comparisons interpolate both fields vertically to 10, 100 and 300 m above their own mesh surface. Four fine vectors are area-averaged over each 500 m by 500 m support before taking the horizontal speed. At 10 m RMS of the speed difference is 0.335 m/s, signed mean −0.215 m/s and 95th absolute percentile 0.669 m/s. The whole-volume comparison aggregates eight fine vectors into each coarse support using the column-volume weights calculated from layer thickness and plan area. Its volume-weighted vector RMS difference is 0.103 m/s. The finer solution still overestimates the local speed at Dego. Two discretisations give a sensitivity measurement. An observed order of convergence or grid-extrapolated solution would require another comparable grid.

## Reproduce

From this directory inside the Val Bormida backend, with its science Python dependencies plus Matplotlib, TeX Live, Latin Modern and a functioning MPI OpenCFD v2512 build:

1. Set `FOAM_BASHRC` and `WIND_PYTHON`. Create the archived coarse case with the sibling [neutral wind runner](../Neutral_Wind/run.sh), passing a new case path ending in `Climatology/Monthly_Regimes/Neutral_Wind/runs/M01-R1` followed by `1 1`. Its standard workflow runs 1,100 initial iterations and the 200-iteration continuation. Existing complete native fields can be reused.
2. Run `bash run.sh` in a fresh directory from this package. The script creates `fine250/`, addresses the four subdomains as a 2 × 2 × 1 decomposition, reconstructs the last two fields and writes the native cell centres. The fine job including processor working files occupies about 400 MiB.
3. Run `"$WIND_PYTHON" analyse_refinement.py` and `"$WIND_PYTHON" paths.py` to recreate the diagnostics and integrated curves. Read `verification.json` for hashes of the native fields and the individual station sampling definitions. The array archive comprises three 60 × 60 planes at 10 m AGL.
4. Run `python3 figure.py` in the plotting environment. PNGs use Latin Modern from the TeX distribution. The PDF figures are typeset by PGF and LuaLaTeX with embedded fonts. Figures show horizontal speeds on the same geographic supports. `paths.json` contains 44 common starting points and streamlines in each native 3D vector field, with 40 s between retained vertices of a 10 s RK2 integration.

[Coarse monthly source and forcing](../Neutral_Wind) · [Project data licences](../../../DATA-LICENCES.md). Code and derived representations follow the backend's licence and its upstream attributions. Atmospheric validation, stability, time-dependent inflow and anthropogenic releases are outside this calculation.
