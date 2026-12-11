# Passive tracer transport over the Val Bormida terrain

How much does the valley solution change when it receives the vertical tracer flux from a heated stack model? The same two valley wind fields drive a unit continuous inert release at each of the two proposed locations, Ferrania and Cengio. The four thermal cases are the fields shown in the notebook. Each has three companion calculations that separate the choice of injection profile, height and turbulent diffusivity. [Sensitivity results](data/sensitivity.json)

## Cases and interpretation

| Input or output | Definition |
| --- | --- |
| Wind | Neutral RANS with same-hour forcing from Mazzucca for the UTC intervals beginning 5 December 2026 at 08:00 and 8 December 2026 at 11:00, as recorded in the [selection](../../Climatology/Monthly_Regimes/Neutral_Wind/Station_Check/Low_Wind_Audit/data/december-native-selection.json). The [independent Dego observations](../../Climatology/Monthly_Regimes/Neutral_Wind/Station_Check/Low_Wind_Audit/data/december-native-comparison.json) assess the driving winds. |
| Valley mesh | 30 × 30 km in UTM 32N (EPSG:32632), with 60 × 60 horizontal cells and 13 terrain-following layers. The first layer spans 0–20 m above ground. |
| Four runs per site and hour | The unsuffixed reference uses a 60 m point release distributed to adjacent cell centres. The `-h100` and `-sc1` runs change respectively the release height to 100 m and the turbulent Schmidt number from 0.7 to 1.0. The `-thermal` run uses the reference stack profile with the original 60 m mouth. |
| Thermal handoff | A [separate heated reference case](../../Thermal/Industrial_Crosswind/) supplies the distribution of tracer flux across a plane 150 m downstream under a 3 m/s crosswind. The flux-weighted height is 98.45 m. The valley source uses the normalised profile, oriented by the local wind at the mouth. The handoff transfers tracer flux in one direction. The valley calculation retains its original wind and diffusivity fields. [Profile and convergence](data/stack-transfer.json) |
| Conservative transport | A native OpenCFD v2512 finite-volume solver uses the original face fluxes and cell eddy viscosity. Valley molecular diffusivity is 1.5 × 10⁻⁵ m²/s. The discrete source is divided by each receiving cell volume and integrates to one. The solver writes the total advective and diffusive face flux used in its matrix. |
| Native field and column integral | The steady concentration coefficient has units s/m³. Multiplying each cell value by its volume, summing over the column and dividing by 250,000 m² gives s/m². In each case JSON, the 3,600 `columns` entries run west to east, then south to north. |
| Station samples | [Three Cairo OPAS station locations](data/receptors.json) are sampled at the 500 m cell containing each coordinate. The eight horizontal neighbours and the station cell give a local spatial range. Each value represents its whole lowest cell. |
| Distance bins | Fractions report shares of the steady inventory *inside the modelled domain*, at 0–1, 1–5, 5–10 and ≥10 km from the stack mouth in plan view. Every variant uses the same radial origin. |

The two intervals are retrospective and conditional on simultaneous observations. The driving wind on 5 December differs markedly in direction at Dego. The reference stack uses assumed geometry and operating conditions, and its crosswind differs from the valley winds at the mouth. No field tracer concentrations were available for verification at the Cairo stations. The numerical results therefore support comparisons between these specified cases. Extrapolating to seasonal frequencies, individual chemical species, ambient concentrations or exposure requires further evidence.

The [Ferrania industrial inlet sensitivity](Inlet_Sensitivity/) compares these frozen valley winds with two episode-specific industrial inlet speeds on the same coarse stack mesh. It includes a separate check on the stability of each heated solution.

## Where the tracer leaves the valley domain

A boundary flux measures the **rate** at which tracer leaves the grid. The first two percentage columns divide the signed net outward flux through each named boundary by the signed flux summed over all six boundaries at the final steady iteration. Each face flux includes advection and diffusion. The ground and lid have zero net tracer flux in all four cases. The unlisted lateral boundaries together account for less than 0.005% in each row.

| UTC date and site | Largest boundary flux | Second boundary flux | Distance to dominant boundary | In-domain inventory at ≥10 km |
| --- | ---: | ---: | ---: | ---: |
| [5 Dec · Ferrania](data/5-ferrania-thermal.json) | South 90.94% | East 9.06% | 6.19 km | 0.94% |
| [5 Dec · Cengio](data/5-cengio-thermal.json) | South 99.72% | East 0.28% | 9.61 km | 20.56% |
| [8 Dec · Ferrania](data/8-ferrania-thermal.json) | West 53.75% | North 46.25% | 20.89 km | 63.43% |
| [8 Dec · Cengio](data/8-cengio-thermal.json) | West 95.90% | North 4.10% | 12.00 km | 40.70% |

Distance is the perpendicular horizontal distance from the reference stack to the boundary plane in UTM 32N. The last column divides the tracer inventory in cells whose horizontal centres lie at least 10 km from the stack by the inventory in **all cells inside the domain**. It describes the spatial distribution of tracer present in the steady solution.

On 5 December the southern boundary is only 6.19 km from Ferrania and carries 90.94% of the net outward flux. Just 0.94% of the tracer inventory on the grid lies beyond 10 km. The calculation resolves transport up to the boundary. The subsequent path, residence time and concentration outside the grid remain unknown.

## Reproduce the fields

Use an OpenCFD v2512 shell with `wmake`, `blockMesh`, `simpleFoam`, `checkMesh` and `postProcess`, and the [project Python dependencies](../../scripts/requirements.txt). The isosurface exporter also uses scikit-image 0.26.0. Start a Bash shell in this directory. The working directory below holds native fields and must be writable.

```bash
code=$PWD
project=$(cd ../.. && pwd)
audit="$project/Climatology/Monthly_Regimes/Neutral_Wind/Station_Check/Low_Wind_Audit"
work=$(mktemp -d)
mkdir -p "$work/wind" "$work/runs" "$work/results"
python3 "$code/scripts/test_diagnostics.py"
(cd "$code/solver" && wmake)
if [ "$(uname -s)" = Darwin ]; then
    export WIND_FOAM_LIBRARY_PATH="$FOAM_LIBBIN:$FOAM_LIBBIN/dummy:$WM_PROJECT_DIR/env/lib"
    export DYLD_LIBRARY_PATH="$WIND_FOAM_LIBRARY_PATH"
fi
for day in 5 8; do
    python3 "$audit/scripts/december_native.py" run "$project/scripts" \
        "$audit/data/december-native-selection.json" "$work/wind" "$day" mazzucca
done
```

The selection fixes each interval and inlet independently of Dego. The wind driver reconstructs the terrain from the versioned elevation raster, solves each wind field to iteration 1300 and writes cell centres. The transport preparer verifies the archived wind-field SHA-256 before accepting it. Exact field hashes can depend on OpenFOAM build and precision. For a different native build, use the [wind verification procedure](../../Climatology/Monthly_Regimes/Neutral_Wind/Station_Check/Low_Wind_Audit/) to score and identify the new fields and supply their verification file explicitly.

To reproduce the published thermal profile anew, build and run the [heated stack reference grid](../../Thermal/Industrial_Crosswind/#calculation-and-reproducibility), assign that native case directory to `heated`, and run the following. Alternatively, copy the published `data/stack-transfer.json` into `$work/results` and proceed directly to the valley runs.

```bash
python3 "$code/scripts/stack_transfer.py" setup "$heated" "$work/heated-transfer"
"$FOAM_USER_APPBIN/valleyTransport" -case "$work/heated-transfer" > "$work/heated-transfer/log.transport"
python3 "$code/scripts/stack_transfer.py" measure "$work/heated-transfer" "$work/results/stack-transfer.json"
```

```bash
for day in 5 8; do
    for site in ferrania cengio; do
        for variant in base h100 sc1 thermal; do
            args=()
            id="$day-$site"
            case "$variant" in
                h100) id="$id-h100"; args=(--height 100) ;;
                sc1) id="$id-sc1"; args=(--schmidt 1) ;;
                thermal) id="$id-thermal"; args=(--profile "$work/results/stack-transfer.json") ;;
            esac
            native="$work/runs/$id"
            python3 "$code/scripts/prepare.py" "$work/wind/$day-mazzucca" \
                "$audit/data/december-native-comparison.json" "$native" "$site" "${args[@]}"
            "$FOAM_USER_APPBIN/valleyTransport" -case "$native" > "$native/log.transport"
            python3 "$code/scripts/diagnostics.py" "$native" "$work/results/$id.json" --cells 46800 --rate 1
        done
    done
done
python3 "$code/scripts/sensitivity.py" "$work/results" "$work/results/sensitivity.json"
python3 "$code/scripts/receptors.py" "$work" "$project/Geography/liguria-no2-nov2026.json" "$work/results/receptors.json"
python3 "$code/scripts/plume_mesh.py" "$work" "$work/results/plume-mesh.json"
python3 "$code/scripts/view_payload.py" "$work" "$work/results/view.json"
```

The [viewer payload](data/view.json) contains the four thermal maps, east–west and north–south vertical sections, the three station samples, and the [two fixed tracer isosurfaces](data/plume-mesh.json) for each field. The mesh exporter interpolates between solved cell centres at 10⁻⁷ and 10⁻⁶ s/m³ and quantises vertices to the nearest metre. Each unaltered field hash links the displayed data to its numerical checks.

The `60` and `120` snapshots are steady iteration counters. For each of the 16 runs the diagnostics check the native source integral, signed flux on each boundary, negative inventory, successive-iterate change and map integral. Across the 16 final fields the largest relative imbalance is 5.43 × 10⁻¹². The greatest absolute negative inventory is 3.61 × 10⁻⁷ of the signed domain inventory.

The [paired comparisons](data/sensitivity.json) report changes using identical sites, grids and wind hashes. These checks quantify numerical consistency and sensitivity on this grid. Spatial accuracy and agreement with observations require separate tests.

## Blender and OpenVDB

With Blender 5.2 and its bundled Python OpenVDB bindings, export the selected native result once its diagnostics have been written. From the Bash session above:

```bash
blender --factory-startup --disable-autoexec -b --python-exit-code 1 \
  -P "$code/scripts/vdb_export.py" -- "$work" 8-ferrania-thermal "$work/vdb"
```

The VDB contains the physical normalised concentration `C_over_Q_s_m3` and an optical `density` grid for display. The exporter conserves the vertical column integral across the remap from the 13 terrain-following layers to 20 m layers. The horizontal cells stay 500 m wide. In Blender one scene unit represents one kilometre. The origin is at easting 445000 m and northing 4910000 m in EPSG:32632, with elevation in kilometres above sea level. The exporter reopens the written file and verifies every physical voxel against the remapped floating-point grid. On the four published cases the largest relative change of inventory in the remap is below 6 × 10⁻¹⁰.

The [C++ solver](solver/valleyTransport.C) carries the SPDX licence GPL-3.0-or-later. The [project code licence](../../LICENCE-CODE) applies to the accompanying original scripts. See [data terms](../../DATA-LICENCES.md) for source data.
