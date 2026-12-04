# Wind over the coast of Savona and the Bormida valley

This export follows air trajectories through the existing 121 × 130 km OpenFOAM domain, from the Ligurian Sea into Piedmont. One measured wind at Colle di Cadibona on 10 January 2022 at 16:00 UTC supplies the inlet condition. The potential-flow calculation describes the response of the terrain to that inlet under a frictionless, source-free assumption. Atmospheric turbulence, buoyant plume rise and chemical transport fall outside this calculation. [Model configuration and observational sources](../README.md)

## Reproduce the figure

Use the Python environment and OpenCFD v2512 installation described in the parent directory. From `Geography/Basin_Flow`, run the existing case once, then export and verify it. If the field already exists, start at the second command. `--case` can point to an existing native run and `--output` can select an output directory.

```sh
./run.sh native forcing.json
python Full_Domain/export.py --case native --output Full_Domain/generated
python Full_Domain/verify.py --case native --output Full_Domain/generated
```

The reference replay used NumPy 2.5.5, SciPy 1.18.1, PyProj 3.8.0, Rasterio 1.5.2 and Shapely 2.2.0.

The exporter reads the native cell velocities from `0/U`, the terrain grid, the forcing and the hydrographic reference polygons. The verifier checks the field digest and resamples every exported point at its rounded 3D position. It verifies the full terrain, faces, paths, boundaries, units, run record and the indices of the selected paths against fixed reference hashes. [Reference result](reference_result.json) · [Readback from the reference run](reference_readback.json)

## Read the data

`view.json` stores terrain vertices and triangular faces, three-dimensional wind paths, a rectangular domain outline, the Bormida–Orba hydrographic outline and 44 path indices for the overview. Coordinates are kilometres east and north of E 445,000 m, N 4,910,000 m in WGS 84 / UTM zone 32N. Elevation is in kilometres above EGM2008. Each path sample contains east, north, elevation and wind speed in m/s. `verification.json` reports source hashes, boundary counts, spot checks and the definition of the sampling scheme.

The field has 500 m horizontal cells and 12 terrain-following layers. There are 64 seed positions across the inlet direction at each of two heights, 100 m and 450 m above the local surface. Second-order midpoint integration follows the velocity in both directions. Each step covers approximately 250 m. The exporter retains alternate steps and both endpoints for display. It stops at the interpolation limit of the original cell centres. This leaves 250 m between that limit and each outer horizontal mesh face. The displayed terrain uses every second surface node, giving 1 km spacing.

In the reference run, 128 paths contain 22,106 retained samples. Speeds along those samples span 0.5218–10.8656 m/s. The paths range from 3.841 to 161.825 km and approach all four horizontal sides of the mesh. The visual selection and the density of display points carry no statistical weight. [Geographic checks](geographic_controls.json)

The coastline and valley reference waypoints are cartographic checks by Simone Testino. The three Piedmont settlement coordinates come from the 2021 ISTAT territorial bases. The hydrographic polygons are credited to ARPA Piemonte. The terrain is produced using Copernicus WorldDEM-90 © DLR e.V. 2010-2014 and © Airbus Defence and Space GmbH 2014-2018 provided under COPERNICUS by the European Union and ESA; all rights reserved. [ISTAT settlement data](https://www.istat.it/storage/cartografia/basi_territoriali/2021/LocalitaPuntuali_21.zip) · [ISTAT reuse terms](https://www.istat.it/note-legali/) · [ARPA Piemonte basin geometries](https://webgis.arpa.piemonte.it/ags/rest/services/acqua/Bacini_idrografici/MapServer/1) · [Copernicus DEM](https://doi.org/10.5270/ESA-c5d3d65)
