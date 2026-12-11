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

## Direct native fields in December 2026

The two dates were fixed before opening the Dego targets for this experiment. On each date, the independent input series identify the first UTC interval with at least 0.5 m/s and a resolved bearing at both Colle di Cadibona and Cairo–Mazzucca. This yielded 5 December at 08 UTC and 8 December at 11 UTC. OPAS station hours are interpreted as intervals starting in CET for the primary test. The sensitivity table reports the actual raw Mazzucca wind at the same target hour if the published time marks the end of the CET interval. [Case selection and input provenance](data/december-native-selection.json)

Each hour was solved twice with OpenCFD v2512. One run used the simultaneous Cadibona wind, the other the simultaneous Mazzucca wind. Both used the same 30 km terrain, 500 m horizontal mesh, 100 m terrain filter and neutral boundary-layer assumptions. The two measured reference winds were also scored directly so that a reader can see what additional information the CFD supplied at Dego. [All four native fields, raw references and target readings](data/december-native-comparison.json)

| UTC interval start | Observed at Dego | CFD forced at Cadibona | CFD forced at Mazzucca |
|---|---:|---:|---:|
| 5 December, 08:00 | 0.80 m/s from 90° | 6.79 m/s from 292° | 0.84 m/s from 320° |
| 8 December, 11:00 | 3.40 m/s from 113° | 4.39 m/s from 134° | 3.34 m/s from 137° |

With Mazzucca forcing, the mean absolute speed error at Dego was 0.052 m/s on these two hours, equivalent to 2.47% of the mean observed speed. The unmodified, simultaneous Mazzucca observations gave 0.20 m/s (9.52%). The mean absolute direction error with Mazzucca forcing was **77.0°**, including a **130.1° error** on 5 December despite the close agreement in speed. With Cadibona forcing, the mean absolute speed error was 3.49 m/s (166.4%) and the direction error 89.7°. Neither observation was a calm. Both dates postdate the original field catalogue. The small sample and two distinct meteorological regimes limit generalisation.

Treating the OPAS timestamp as the end of the CET interval gives a raw Mazzucca wind of 1.9 m/s instead of 0.9 m/s on 5 December, and 4.5 instead of 3.7 on 8 December. Against the same Dego intervals, the raw-reference mean absolute speed error then rises to 1.10 m/s (52.38%). All four direct CFD comparisons use the initial CET interpretation. All four passed the mesh and net-flux checks and reached 1,300 iterations. The final pressure residuals of 0.00183–0.00266 exceed the original 0.0001 criterion. A close speed match over two hours provides insufficient evidence for pollutant transport or for an annual error bound.

To repeat this comparison, obtain the OMIRL extracts described in the [December retrospective verification](README.md) and the frozen Mazzucca wind snapshot in this package. In a shell with the solver active, run:

```sh
"$WIND_PYTHON" scripts/december_native.py select "$DECEMBER_CACHE/ME00200.csv" \
  data/december-mazzucca-wind.json december-native-selection.json
for day in 5 8
do
  for station in cadibona mazzucca
  do
    "$WIND_PYTHON" scripts/december_native.py run ../../../../../scripts \
      december-native-selection.json "$EXPERIMENT_RUNS" "$day" "$station" || exit 1
  done
done
"$WIND_PYTHON" scripts/december_native.py score ../../../../../scripts \
  december-native-selection.json "$EXPERIMENT_RUNS" "$DECEMBER_CACHE/ME00338.csv" december-native-replay.json
```

[Geodetic, station and AROME checks on both December directions](DECEMBER_DIRECTION.md) trace the 130° error at Dego to a large observed difference between sites.
