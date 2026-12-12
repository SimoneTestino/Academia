# Station-excluded wind and regional tracer transport

Can spatially weighted wind measurements improve the coastal calculation at sites whose observations are withheld? The two test hours are 5 December 2026 at 08:00 UTC and 8 December at 11:00 UTC. We compare the same 19 OMIRL sites against every wind solution. The conditioned carrier reduces the pooled speed error. It **misses the 20% target at all six site-hours reserved for the transport test**. The four tracer fields below illustrate how the wind assumption affects the result. They cannot establish future pollutant levels.

[Station samples and all scores](data/network-check.json) · [Influence of individual observations](data/donor-check.json) · [Transport shares and receptor cells](data/shoreline-check.json) · [Upper boundary test](data/lid-check.json)

## The numerical experiment

Keep the original 121 × 130 × 13 finite-volume mesh, the WRF input, the neutral RANS field and the eight existing tracer cases. The new analysis changes the horizontal wind before the conservative projection. A station contributes its observed vector minus the local **unprojected** WRF vector. Bilinear sampling uses the first layer of native cell centres, approximately 10 m above terrain. Wind components are rotated between UTM zone 32N and geographic east and north. Model snapshots at the hour start are compared with hourly observations. Mast heights remain unconfirmed.

For station \(i\), let \(d_i\) be the horizontal distance in metres, \(h_i\) its bilinear model terrain height and \(h\) the local model terrain height. The correction at height \(z\) above ground is

$$
w_i=\exp\left[-\tfrac12\left(\frac{d_i}{10\,000}\right)^2
              -\tfrac12\left(\frac{h-h_i}{200}\right)^2\right],\qquad
\Delta\mathbf u=\exp\left[-\frac{\max(z-10,0)}{150}\right]
\frac{\sum_i w_i(\mathbf u_{i,\mathrm{obs}}-\mathbf u_{i,\mathrm{WRF}})}{1+\sum_i w_i}.
$$

The unit background weight reduces the correction away from observations. The fixed distance, terrain and height scales are sensitivity assumptions. The height term confines the direct adjustment toward the surface. The original vertical velocity enters the projection unchanged. OpenFOAM then solves for the correction potential, updates the face flux and reconstructs the corresponding cell velocity. Projection can change all three components. Surface corrections alone do not describe the temperature stratification or flow around unresolved ridges.

### Which stations are held out?

* Dego–Girini, Colle di Cadibona and Savona–Istituto Nautico never supply corrections. The primary projection excludes them together and omits donors within 1 km. Only that projection drives both release sites for each date.
* For the other 16 sites, 10 km UTM blocks are assigned to five groups by `(floor(x/10000) + 2*floor(y/10000)) mod 5`. Each projection withholds one group plus the permanent three and applies the same 1 km clearance. Each score uses the field in which that station was omitted. The pooled 38 pairs therefore span twelve full projections, including ten diagnostic projections.
* Mazzucca provides the separate RANS forcing. It is excluded from verification. Donor speeds must be at least 0.5 m/s with a resolved direction, or exactly zero. The primary case uses 12 donors on 5 December and 16 on 8 December.
* [The verification script](scripts/verify.py) can replace every withheld measurement by 99 m/s from 10° and confirm that the three-dimensional input to each projection stays identical in every cell. This checks local data exclusion. It cannot verify whether an operational weather model assimilated any station independently.

## Velocity and direction at measured locations

WAPE is the sum of absolute speed errors divided by the sum of measured speeds. The point criterion counts individual positive observations within ±20%. Circular direction error requires both speeds to reach 0.5 m/s and a resolved observed direction. The vector error uses the geographic east–north velocity difference wherever the observed vector is resolved.

| Wind | MAE (m/s) | WAPE | Within 20% | Mean angular error (pairs) | Vector MAE (m/s, 34 pairs) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Neutral RANS | 1.683 | 62.7% | 10/38 | 42.8° (34) | 2.697 |
| Raw WRF | 1.552 | 57.8% | 6/38 | 43.0° (33) | 2.333 |
| Projected WRF | 1.509 | 56.2% | 7/38 | 42.3° (33) | 2.280 |
| Station adjustment before projection | 1.359 | 50.6% | 8/38 | 41.4° (33) | 2.135 |
| Projected station adjustment | 1.320 | 49.2% | 9/38 | 41.1° (33) | 2.090 |

On 5 December WAPE changes from 64.6% for projected WRF to 64.3% after conditioning. On 8 December it changes from 48.1% to 34.5%. Neither of the two observed calms is detected, and there is one false calm. Two snapshots cannot establish seasonal performance.

| UTC | Held-out station | Measured m/s, from | Conditioned m/s, from | Speed error | Direction error |
| --- | --- | ---: | ---: | ---: | ---: |
| [5 Dec 08:00](data/5-conditioned-stations.json) | Dego | 0.8, 90° | 1.72, 320° | +115.1% | 130.3° |
| | Cadibona | 8.1, 293° | 5.34, 319° | −34.0% | 25.7° |
| | Savona | 2.6, 315° | 3.62, 330° | +39.2% | 14.9° |
| [8 Dec 11:00](data/8-conditioned-stations.json) | Dego | 3.4, 113° | 5.39, 153° | +58.6% | 39.9° |
| | Cadibona | 4.9, 135° | 3.82, 126° | −22.1% | 9.3° |
| | Savona | 2.2, 90° | 1.62, 70° | −26.3% | 20.3° |

### Why does Dego get worse?

At Dego on 5 December, the raw WRF value is already 1.36 m/s from 332°. Projection alone gives 1.26 m/s from 331°. The largest station weight there comes from Stella–Burdone, 13.93 km away. The model surface differs by only 74 m at the two sites, but the interpolated terrain between them rises another 134 m above the higher endpoint. Horizontal proximity and comparable elevation offer no guarantee of similar local flow.

In an exploratory [single-donor removal](scripts/check_donor.py), we repeat the projection without Stella, retaining all other donors. Dego drops from 1.72 to 1.23 m/s. The angular error still reaches 119.3°. On 8 December removing Stella reduces the speed error from 58.6% to 55.1% but increases angular error from 39.9° to 49.0°. This identifies sensitivity to transferring an observation across terrain. The residual error also exists in the background wind. The transport experiment retains the original rule throughout.

A [spatial check around each anemometer](data/neighbourhood.json) retains the original bilinear score. All nine surface cells around Dego on 5 December give 1.61–1.98 m/s and angular errors of 128.8–135.7°. On 8 December all nine give 5.22–5.53 m/s against 3.4 m/s measured. Selecting another nearby cell would not resolve the discrepancy. At Cadibona the interpolated terrain is 298 m above sea level, compared with a reported site elevation of 385 m. Fine detail in the source topography does not guarantee accurate exposure on the smoothed 1 km flow mesh.

## What is actually transported?

The hashes in each scalar file trace the native `U` and `phi` back to the primary projection in [the network check](data/network-check.json). Maximum cell divergence across all twelve projections stays below 2.67 × 10⁻¹² s⁻¹. Each 60 m scenario stack uses local mouth wind to orient the same 150 m downstream transfer section. The reference profile was computed for 3 m/s while conditioned mouth speeds span 4.22–6.94 m/s. The profile therefore does not account for local changes in thermal rise. The scalar solver retains neutral RANS turbulent viscosity and a turbulent Schmidt number of 0.7. Unit releases are passive and stationary.

| Case and volume | Inventory ≥50 km | Net top flux / release | Top flux with lid diffusion off | Column L1 change / primary inventory |
| --- | ---: | ---: | ---: | ---: |
| [5 Dec Ferrania](data/5-ferrania-conditioned.json) · [NPZ](data/5-ferrania-conditioned.npz) | 18.4% | 0.51% | 0.20% | 0.15% |
| [5 Dec Cengio](data/5-cengio-conditioned.json) · [NPZ](data/5-cengio-conditioned.npz) | 24.5% | 1.18% | 0.46% | 0.39% |
| [8 Dec Ferrania](data/8-ferrania-conditioned.json) · [NPZ](data/8-ferrania-conditioned.npz) | 20.3% | 75.96% | 19.46% | 56.96% |
| [8 Dec Cengio](data/8-cengio-conditioned.json) · [NPZ](data/8-cengio-conditioned.npz) | 13.9% | 82.41% | 25.01% | 57.63% |

The maximum absolute imbalance of the four primary unit releases is below 5.13 × 10⁻¹³. All four have zero negative cells and identical inventory fields at the two final writes. The upper-boundary test changes only the diffusive face coefficient on the open lid. Its large effect on 8 December precludes a confident interpretation of downwind inventory, even with excellent numerical conservation. Inventory beyond a radius measures material present in those columns at steady state. It cannot be read as ground-level exposure or the fraction of emissions that reaches a town.

## Reproduce the check

Use the full Val_Bormida checkout. Set `PROJECT` to that directory, `NATIVE` to the working directory created by the original coastal replay and `WORK` to a new scratch directory. Build the published OpenFOAM v2512 solvers, including the version of `valleyTransport` supporting `lidDiffusivityFraction`. Set `OUT` to a new output directory. Python needs NumPy, SciPy, pyproj, Pillow and scikit-image.

```sh
ROOT="$PROJECT/Transport/Coastal_December"
SCRIPTS="$ROOT/Conditioning/scripts"
NETWORK="$ROOT/WRF/Network/data/stations.json"
python3 "$SCRIPTS/condition.py" "$PROJECT" "$NATIVE" "$WORK" "$NETWORK" "$OUT"
python3 "$SCRIPTS/check_neighbourhood.py" "$PROJECT" "$NATIVE" "$WORK" "$OUT"
python3 "$SCRIPTS/check_donor.py" "$PROJECT" "$NATIVE" "$WORK" "$OUT"
python3 "$SCRIPTS/check_lid.py" "$PROJECT" "$WORK" "$OUT" --solve
python3 "$SCRIPTS/verify.py" "$PROJECT" "$OUT" --native "$NATIVE"
```

For a compact readback, set `OUT="$ROOT/Conditioning/data"` and run the last command without `--native "$NATIVE"`. This checks the published station subset, spatial exclusion, reference station values, error calculations, tracer input digests, column integration, upper boundary test and shoreline output. Full replay also produces the web reader directly from the four scalar volumes.

The material follows the parent repository's code and data licenses and preserves the source providers' applicable terms. The wind analysis is a retrospective experiment using simultaneous observations.
