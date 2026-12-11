# Paired OpenFOAM tests of terrain smoothing and wind forcing

## Terrain at Saliceto–Bergalli and Dego–Girini

Five existing 2024 catalogue hours overlap the independent Bergalli wind archive. We repeated all five in OpenCFD v2512 with a Gaussian terrain filter of 100 m standard deviation, the spacing of the input raster. The reference uses 250 m. Both runs use the same source elevations, grid of 60 × 60 × 13 cells, roughness of 0.30 m, neutral atmosphere and observed inlet wind at the pass. Numerical schemes and solver settings match byte for byte. The target stations supply no boundary values.

At the projected Bergalli location the reconstructed ground falls from 431.18 to 420.63 m above sea level. The input mosaic gives 387.91 m. The 500 m grid still bridges much of the valley floor. At Dego the corresponding ground elevations are 424.90 and 422.93 m, against a station elevation of 450 m. Horizontal bilinear interpolation is performed on the four ground vertices separately from interpolation among the wind cell centres. [Raster and station cross-check](data/bergalli-terrain.json)

| Five common UTC intervals per station | Mean observed speed | Reference MAE | Reduced-filter MAE | Reduced-filter NMAE | Observed calms recovered |
|---|---:|---:|---:|---:|---:|
| Bergalli, right endpoint | 0.52 m/s | 3.029 m/s | 2.763 m/s | 531.4% | 0 of 3 |
| Dego, hourly mean | 1.36 m/s | 2.289 m/s | 2.238 m/s | 164.6% | 0 of 1 |

At Bergalli four of five absolute errors decrease. The October one increases slightly. Interpolating both horizontal velocity components to the station gives MAEs of 3.122 and 2.816 m/s. Moving the Bergalli instantaneous sample to the left endpoint gives nearest-cell MAEs of 2.659 and 2.641 m/s. The geometry change has a measurable effect, but neither station meets the 20% aggregate speed-error target. Direction errors for the reduced filter average 15.6° on the two resolved Bergalli pairs and 107.6° on four Dego pairs. These hours were selected by Dego regime and had been inspected before the terrain experiment. Their scores describe this particular test. [Station pairs, diagnostics, input and field hashes](data/terrain-filter-comparison.json)

All five candidate meshes passed the solver's mesh checks. All reached the 1,300-iteration cap. The final pressure residuals range from 0.00170 to 0.00218, above the original 0.0001 criterion. RMS differences in velocity between iterations 1,200 and 1,300 stayed below 0.00022 m/s. Low drift and balanced boundary fluxes describe numerical behaviour. The station comparisons provide the separate test against observed wind.

## Reproduce the terrain experiment

Use the tools in the [base wind package](../../../../../scripts/), the original regional terrain raster and the Python environment described there. The native fields are large and remain in the research workspace. The public JSON records the numerical checks, the source SHA-256 values and both the measured and calculated station velocities. The Bergalli speed and direction are regular instantaneous values at the end of each UTC hour. Dati forniti dall’Agenzia Regionale per la Protezione Ambientale del Piemonte.

From this directory, set `WIND_PYTHON` to an absolute path, source the OpenCFD v2512 environment and point `REFERENCE_RUNS` to the five archived case directories. If needed, rebuild the reference cases with the [monthly replay](../../run.sh), passing a new output directory, month and rank. Set `BERGALLI_2024` to the three CSV files' directory described in the [acquisition notes](README.md). Use a new `EXPERIMENT_RUNS` directory for the alternative wind fields.

```sh
export WIND_FOAM_LIBRARY_PATH="${DYLD_LIBRARY_PATH:-}"
unset DYLD_LIBRARY_PATH
for id in M03-R3 M06-R3 M08-R2 M09-R1 M10-R1
do
  "$WIND_PYTHON" scripts/terrain_filter_run.py ../../../../../scripts \
    "$REFERENCE_RUNS" "$EXPERIMENT_RUNS" "$id" || exit 1
done
"$WIND_PYTHON" scripts/terrain_filter_check.py ../../../../../scripts \
  "$REFERENCE_RUNS" "$EXPERIMENT_RUNS" ../../assets/index.json \
  data/bergalli-native-fields.json "$BERGALLI_2024" terrain-filter-replay.json
```

The checker verifies the exact archived reference velocity hashes and the forcing metadata. A reconstruction on a different solver build can produce different floating-point bytes. Both the native cell value and the interpolated result are retained to expose spatial sampling sensitivity.
