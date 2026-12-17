# A changing wind and a continuous source

[Val Bormida](../../../) · [Wind observations](../WRF/Verification/) · [Industrial crosswind](../../../Thermal/Industrial_Crosswind/) · [Marine boundary](../)

**Start with the [six-day experiment](Continuous/).** The calculation keeps the source on, with 48 hours for the tracer to accumulate and 96 hours for comparison. At Mazzucca, the order of the two sites reverses when the wind reconstruction changes. [Independent wind checks](Continuous/data/wind-check.json) and a [separate test of previous readings](Assimilation/Local_History/) explain why this matters. The shorter experiments below isolate individual changes in the transport.

## Two twelve-hour episodes

A site 7.37 km from Bragno can put more tracer in its model cell than one 2.36 km away. In the 5 December case, Cengio gives the larger 12 h mean there. On 8 December, Ferrania does. The comparison holds the source rate fixed. Neither site has a measured stack release in this study.

| At Bragno, lowest 20 m of a 1 km cell | Ferrania | Cengio | Higher signal in the surrounding nine cells |
| --- | ---: | ---: | --- |
| 5 December 2026, 02–14 UTC | <0.001 | 0.026 | Cengio in 8 of 9 |
| 8 December 2026, 05–17 UTC | 0.168 | <0.001 | Ferrania in 9 of 9 |

Unit for this table is µg/m³ of a **passive tracer per 1 g/s**. Each site is run alone. This is the `tag` experiment, which counts mass emitted during those twelve hours. The stack is already at its operating conditions. The tag starts with no previously emitted mass. The last column compares paired cells at the same locations. A change of sign within the neighbourhood warns against attributing the result to one street.

## What determines the answer?

* **Wind.** At Dego, Cadibona and Savona the projected regional field misses the 20% study target. Its absolute speed error divided by total observed speed is 41.5% over 72 pairs. Only 20 pairs are individually within 20%. The two definitions answer different questions. See [72 matched observations](data/projected-wind.json) and the [time convention](DESIGN.md). Wind direction denotes the direction **from** which air arrives. Model velocities are vectors towards the destination.
* **Resolution.** Holding the 60 km subdomain fixed, compare 1 km and 500 m cells at identical hours. The aggregate wind error barely changes. The two larger Bragno responses change by about −47% and +31% at the containing cell. Inspect the [common footprints](data/terrain-comparison.json) separately from the point sample. A precise elevation map alone cannot resolve the wind. [Test design](TERRAIN_TEST.md) · [Wind scores](data/terrain-score.json).
* **Mixing and boundaries.** In the 8 December Ferrania run about 43% of tagged mass crosses the 4 km top in 12 hours. Retaining the wind and substituting the local boundary-layer mixing diagnostic takes this to about 0.03%. This large change matters. Vertical loss, lateral exit, mass still over the sea and deposition are four distinct quantities. The model has zero deposition. [Paired cases](data/contrasts.json) · [Balances](data/accounts.json).
* **Initial rise.** A separate 3D calculation uses a 60 m outlet, about 2.61 m internal diameter, 140 °C gas and 10 °C surroundings. The cross-section 150 m downstream carries 1.7% of the tracer flux below outlet height at 3 m/s, versus 31.2% at 6 m/s on the finer mesh. This material is still airborne. [Flux shares](data/plane-flow.json) · [Release protocol](COUPLING.md).
* **Health and air measurements.** These hours cannot predict annual exposure or illness. The [nitrogen comparison](Nitrogen/) relates a tracer to measured mass solely to show scale. Read the [annual observations](../../../Observations/Cairo_Stations/Annual_Context/) for observed air quality.

## Does finer terrain help?

A [matched comparison on four local grids](Nested/) separates the footprint of the simulation, mesh spacing and terrain smoothing. In the two twelve-hour windows the absolute speed error relative to total observed speed falls from 33.7% to 26.0% at the exposed pass. It rises from 73.4% to 84.4% at Dego. At Bragno the response to the Cengio release on 5 December changes by a factor of about 21 at the same one-square-kilometre support. This rules out a precise receptor-level forecast from the current runs.

## Can station observations constrain the three-dimensional flow?

The [station-denial experiment](Assimilation/) follows the measurements into the pressure equation and then into the transport solver. It compares all 576 hours of four fixed periods and a [further 288 hours](Assimilation/Post_Projection/). The [survey of 43 locations](Assimilation/Exposure/) tests whether fine-scale terrain alone helps at an unseen station.

## Inspect without a solver

From this directory, install the project's [Python requirements](../../../scripts/requirements.txt) plus `h5py==3.16.0` and `pyshp==2.3.1`. Use Python 3.13 without optimisation so assertions remain enabled. These commands do not call the network or modify the results.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
project=$(cd ../../.. && pwd)
python scripts/check.py
python scripts/plane_flow.py
python scripts/terrain_report.py
python scripts/terrain_compare.py
python Nitrogen/scripts/scale.py "$project"
```

The first command verifies the five sets of 24 face-flux references, 84 transport histories, 1,080 receptor histories, 48 volume frames and two native thermal data sets. It recomputes the signed flux balances and aggregates. A successful replay only establishes numerical consistency.

The [15 addresses](data/stations.json) are sampling coordinates. [Cell responses](data/surface-response.json) include neighbouring cells and alternative reported coordinates. Values in `data/runs` are normalized by the source, with inventory in seconds. A mass rate in g/s times an inventory in s gives grams. A concentration divided by source rate is in s/m³. Multiplying by the rate in g/s and by 10⁶ gives µg/m³.

## Reproduce the fields

Use OpenCFD v2512 with a writable `FOAM_USER_APPBIN` and `wmake`. Keep the processed inputs, the initial cases and the scratch runs separate. Use the same binary and mesh across comparisons. [Regional replay](../#reproduction), [conditioning](../Conditioning/) and [instrument extraction](../WRF/Network/) produce the native case roots `NATIVE`, `CONDITIONED` and the full 96-hour JSON file `STATIONS`. The two-hour network example alone is insufficient. Use the [ICON input procedure](../WRF/Verification/ICON/) for the 10 m wind, pressure-level wind and geopotential archive `ICON`. The WRF source is the [Parthenope archive](https://data.meteo.uniparthenope.it/files/wrf5/d02/history/). A change in the provider file, timestep labels or hashes must be investigated before comparing numbers.

```bash
# New scratch location. Keep the published data immutable.
work=$(mktemp -d)
out="$work/data"
wrf="$work/wrf-profiles"
aloft="$work/wrf-aloft"
series="$work/sequence"
verify="$project/Transport/Coastal_December/WRF/Verification"
mkdir -p "$out/runs" "$out/relief" "$work/advance" "$series" "$wrf" "$aloft"
cp -R data/nearfield "$out/"
cp data/stations.json "$out/"
(cd solver && wmake)
export PATH="$FOAM_USER_APPBIN:$PATH"

python scripts/profiles.py "$project" "$wrf" "$out"
python scripts/aloft.py "$project" "$wrf" "$aloft" "$out"
python scripts/upper_grid.py "$project" "$NATIVE" "$work/upper"
for method in regional anchor icon_surface icon_levels elevated
do
  python scripts/wind_sequence.py "$project" "$NATIVE" "$wrf" "$verify/data" "$STATIONS" \
    "$out" "$series/$method" --carrier "$method" --icon "$ICON" \
    --aloftdir "$aloft" --uppergrid "$work/upper"
done
python scripts/verify_carriers.py "$project" "$verify" "$STATIONS" "$series" "$out"
python scripts/boundary_layer.py "$project" "$NATIVE" "$work/upper" "$wrf" "$aloft" "$out" "$work/mixing"
python scripts/plume_rise.py "$project" "$NATIVE" "$CONDITIONED" "$out" "$wrf" "$aloft" "$series/regional" "$out/release.json"
python scripts/moving_source.py "$project" "$NATIVE" "$CONDITIONED" "$series" "$out"
```

`regional` refers to surface innovations on the WRF midpoint. `anchor` also uses the Mazzucca anemometer where available. `icon_surface` changes only the near-surface wind specification. `icon_levels` uses ICON's horizontal vectors at the available pressure levels above the terrain and starts with zero vertical wind. `elevated` extends the regional experiment to 8 km. In each case a native finite-volume potential correction supplies conservative face fluxes. The atmospheric fields retain the resolution and physical assumptions of their parent model. Projecting the fluxes does not turn them into a local meteorological forecast.

The `regional` tracer run starts with a prescribed steady field. The other cases isolate new emissions. `stationary_tag` freezes the carrier at the centre hour. `sc1_tag`, `insulated_tag` and `blend_tag` test mixing, lid diffusion and spatial discretisation. The `pbl` cases use a scalar mixing diagnostic derived from the [YSU formulation in WRF](https://github.com/wrf-model/WRF/blob/v4.3/phys/module_bl_ysu.F#L1118-L1207). They omit nonlocal transport and do not duplicate the YSU implementation. `rotate_tag` changes the injection direction. `adaptive_tag` couples rotation and thermal lift. `analytic_tag` uses rise alone. `host_tag` changes the horizontal assignment. The reference tag holds the source transfer constant to isolate the changing wind.

```bash
python -c 'import sys; sys.path.insert(0,"scripts"); from reduction import CYCLE; print("\n".join(f"{v} {dt}" for v,dt in CYCLE))' > "$work/variants"
while read -r variant seconds
do
  python scripts/advance.py "$project" "$NATIVE" "$CONDITIONED" "$series" \
    "$work/advance" "$out" --variant "$variant" --dt "$seconds" \
    --uppergrid "$work/upper" --mixing "$work/mixing" || exit 1
done < "$work/variants"
python scripts/reduction.py "$out" --batch "$project" "$work/advance" "$work/batch.json"
python scripts/reduction.py "$out" --merge "$work/batch.json" --write
python scripts/column_plate.py --data "$out" --native "$work/advance"

python scripts/terrain_test.py "$project" "$NATIVE" "$wrf" "$STATIONS" "$out" "$work/relief"
python scripts/terrain_report.py --data "$out" --write
python scripts/terrain_transport.py "$project" "$NATIVE" "$CONDITIONED" "$work/relief" "$out"
python scripts/terrain_compare.py --data "$out" --write
```

A full replay needs several gigabytes. The batch reducer can also take disjoint `--variants` and merge their receipts after all 84 cases finish. The solver rejects out-of-order states, significant negative inventory and balance failures. `data/nearfield` retains **failed as well as passed** steady thermal runs. For example, the 2 m/s fine case did not pass. Use `scripts/stack_curve.py` to regenerate samples, `scripts/stack_volume.py` for the two accepted fine volumes and `scripts/plane_flow.py` for comparisons on common physical faces. The four coarser response sections used by the handoff and the two finer fields used for display have different roles.

`scripts/traces.py` integrates instantaneous 100 m wind lines. `scripts/view_packet.py` and `scripts/export_vdb.py` prepare the WebGL and OpenVDB views. Display fields are compressed separately. None supplies the numbers in the station tables. Mesh and display diagnostics are in [display.json](data/display.json) and [stack-volume.json](data/stack-volume.json). Input hashes identify exact snapshots. Solver round-off may differ with compiler and hardware.

[Code licence](../../../LICENCE-CODE) · [Data terms](../../../DATA-LICENCES.md) · External datasets retain their source terms.
