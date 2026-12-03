# Val Bormida • display terrain and elevation checks

Reconstruct the lightweight surface used for the 121 km × 130 km overview and air-quality map from the same public elevation grid. Near the five reference positions the display uses the 100 m input spacing. At greater distances the two display profiles allow up to 1,000 or 500 m between supports. Refinement inserts points while preserving every support in the coarse surface.

From this directory, using Python and NumPy, run:

```sh
python3 -m pip install numpy
python3 -m unittest -v test_relief.py
python3 run.py inputs results --download
```

The two HTTPS downloads are the public grid metadata and 3,151,022 binary bytes of elevations. Their SHA-256 values are pinned in `run.py`. Once the inputs are present, omit `--download` for offline replay. Run `python3 profile.py inputs results` with Matplotlib installed to regenerate the two profile figures. The verification environment used NumPy 2.5.5 and Matplotlib 3.11.2. Generated assets belong in the selected results directory.

## Reading the results

`geometry-check.json` compares the elevation of both meshes against the 1,575,511 original lattice nodes using the displayed triangle diagonal. It reports elevation residuals, the positive-elevation subset, the largest absolute discrepancy and checks at Ferrania, Cengio and the three Cairo monitoring stations. The 95th percentile of the absolute elevation residual across the domain is 90.3 m at the coarse setting and 47.0 m with the finer mesh. These numbers measure display simplification of the input digital surface model. Independent ground observations would be needed to assess elevation accuracy.

`val-bormida-terrain-500m.glb` contains 125,944 vertices and 250,470 triangles, indexed surface normals and UV coordinates. The binary readback checks vertex elevations, orientation and extent, unit normals, triangular connectivity and boundary edges. All 1,416 boundary edges lie on the exterior. It opens in Blender through **File → Import → glTF 2.0**. Both the horizontal geometry and vertical elevations use metres at 1:1. The local origin is E 440500, N 4920000 in EPSG:32632. The vertical axis is glTF Y. Z increases towards the south. The vertical reference is EGM2008. The asset contains just the landscape geometry. Satellite imagery, the finer regional 5 m mosaic, airflow and pollutant fields are separate resources.

## Sources and reuse

Copernicus GLO-90 is a digital surface model. It includes structures and vegetation where present. The published data were resampled to 100 m on the UTM zone 32N display grid and rounded to whole metres. The GLB is an adaptation under the Copernicus GLO-90 licence. The credit and required liability notice travel both in its metadata and in the adjacent text file. The repository code licence applies to original scripts. [Data product](https://doi.org/10.5270/ESA-c5d3d65) · [Data licence and required notices](DATA-LICENCE.txt) · [Source grid metadata](https://colivingliguria.pages.dev/data/environment/quality-wide-terrain.json).
