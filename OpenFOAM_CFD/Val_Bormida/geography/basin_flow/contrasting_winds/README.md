# Two observed wind directions on the same Savona–Piedmont grid

At Colle di Cadibona the inlet measurements were 4.3 m/s from 315° on 10 January 2022 at 16:00 UTC and 5.1 m/s from 135° on 6 February 2022 at 20:00 UTC. In the February hour Dego–Girini also recorded wind from 135°. The hourly records come from the five-year ARPAL catalogue. The two dates illustrate opposing flows. The monthly frequencies belong to the five-year station record.

Each OpenCFD v2512 potentialFoam run solves the source-free velocity field over the same 242 × 260 × 12 finite-volume mesh. The 500 m horizontal cells cover 121 × 130 km. The ground and lid are impermeable slip surfaces. Each case assigns an observed horizontal wind vector to the upwind faces and uses outflow conditions on the other faces. At the pass, meridian convergence transforms true bearings into UTM grid bearings. With east and north geographic axes the components of wind coming from direction θ are −s sin θ and −s cos θ, respectively. [NCAR Earth Observing Laboratory, Geographic wind direction](https://www.eol.ucar.edu/content/wind-direction-quick-reference).

The integrator follows the reconstructed native U vectors in both directions. Each export contains 128 complete trajectories and a reference selection of 44 for display. The numerical replay compares the plotted speed to the source velocity and checks that every displayed segment travels with the model wind. For a chord whose midpoint falls below the valid terrain-following interpolation layer, the test uses the available native endpoint vectors. The receipt counts these exceptions explicitly.

## Reproduce

From the basin_flow directory, first build the original January case in native/ using its documented workflow. Point FOAM_BASHRC and WIND_PYTHON to the OpenFOAM and Python installations. The February run uses the verified January mesh, with a separate case directory and U field.

```sh
python full_domain/export.py --case native --output full_domain/generated
python contrasting_winds/forcing.py
./run.sh contrasting_winds/native contrasting_winds/forcing.json --result contrasting_winds/result.json --mesh native/constant/polyMesh
python contrasting_winds/trajectories.py --output contrasting_winds/generated
```

The generated `view.json` stores the February path coordinates and speeds. A [compact copy](view.json) is provided for inspection without OpenFOAM. The January paths come from the full-domain export. Compare `generated/verification.json` with the [reference segment and speed checks](verification.json). [February solver record](result.json) · [ARPAL-derived forcing](forcing.json).

The two fields capture terrain deflection in a simplified inviscid model. Regional surface drag, buoyancy, stratification, atmospheric stability and stack emissions require different inputs and physics. The 36 steady neutral RANS cases in the monthly comparison have their own 30 × 30 km calculation domain and use the simultaneous pass measurement for each selected hour.

## Seed-height sensitivity

For each of eight seed heights from 30 to 1,000 m above local model ground, the streamline integration uses the same 64 horizontally distributed start points and the native velocity of the selected hour. Streamlines can change height after they leave their seed. A level selection changes the traced trajectories. The 24-line cartographic subset is taken from the same level. Station elevations and instrument-height metadata are kept separate from model ground elevation.

To regenerate the eight height levels after reproducing both native fields, run `python contrasting_winds/height_atlas.py --output contrasting_winds/generated`. Compare the generated `height-verification.json` with the [reference digest and checks](height-verification.json). The [public station coordinates](stations.json) locate the inlet at Colle di Cadibona and the comparison station at Dego–Girini. Station elevation and the model ground are distinct. Anemometer heights are unverified.
