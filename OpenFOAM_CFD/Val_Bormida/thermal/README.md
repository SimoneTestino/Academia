# Thermal convection in a closed cavity

This independent exercise runs 40 physical seconds of transient buoyant air flow in a closed 10 × 5 × 10 m cavity. The floor has a 2.5 × 2.5 m patch at 312 K. The initial air and the remaining walls are at 300 K. The Boussinesq approximation uses βΔT = 0.036. OpenFOAM's vertical coordinate is y (gravity towards −y). The display maps it to Blender z.

This exercise uses the installed OpenCFD v2512 `hotRoom` tutorial for `buoyantBoussinesqPimpleFoam`. The original Python/shell orchestration, diagnostics and figure code in this directory are covered by the parent code licence. Upstream OpenFOAM tutorial files and solvers are supplied by the separately installed OpenFOAM distribution under its GPL terms. The launcher copies the installed tutorial into a new local case directory. [OpenFOAM releases and licensing](https://www.openfoam.com/legal/open-source). No upstream dictionaries, solver executables, VDB sequences, or large numerical runs are distributed here.

## Run and inspect

Set `FOAM_BASHRC` to the installed v2512 `etc/bashrc`. From this directory use:

```sh
./run.sh runs/cavity32 32
python3 volume.py runs/cavity32 checks
python3 verify.py checks/checks-32.json
```

The optional mesh sizes 48 and 64 use the same domain and heated area. The three grids contain 16,384, 55,296 and 131,072 cells. The solver limits the Courant number to 0.4; the highest observed values across the reference runs were 0.0844, 0.1321, and 0.1713. Recorded temperatures and velocities are cell-centred. For the finest grid at 40 s, maximum air temperature is 301.817 K and the highest cell centre with excess above 0.1 K is 1.953 m. These values depend on grid, time and threshold.

`volume.py` requires NumPy. Its optional `--vdb` switch additionally requires Python bindings for OpenVDB. To reconstruct the illustrated case, run `./run.sh runs/cavity64 64` and `python3 volume.py runs/cavity64 volume --vdb`, then `mkdir -p checks && cp volume/checks-64.json checks/`; then run `blender --background --factory-startup --python blender_volume.py -- --render`. Keep the resulting scene beside the `volume/` sequence. `figures.py` reads the native 64-grid fields and rendered frames, and writes Italian and English figures and videos; it additionally requires Matplotlib, Pillow and an `ffmpeg` executable. For a numerical check alone, run the three commands above with an empty case directory.

The volume displays the computed temperature excess of ordinary air. Its optical opacity is a rendering choice. This box has no atmospheric wind, stack, pollutant source, combustion or deposition. It provides a reproducible convection exercise and has no site-specific interpretation.

Once the 64-grid case and `volume/` sequence are present, run `python3 check_vdb.py` with NumPy and OpenVDB Python bindings. The check compares all 20 frames of both grids, voxel by voxel, to native OpenFOAM cell temperatures and verifies their spatial transform. It records errors and file hashes in `checks/vdb-roundtrip.json`. Use `--root DIRECTORY` to select an alternative local case/volume root.
