# Why the Mazzucca-forced field misses the wind direction at Dego on 5 December

On 5 December 2026, 08:00–09:00 UTC, Dego–Girini reported 0.8 m/s from 90°. The simultaneous inlet from Mazzucca was 0.9 m/s from 322.4°, already **127.6° from the observed bearing**. The solved field at Dego was 0.84 m/s from 319.943°. The neutral solution turned the inlet wind by −2.46°, leaving a shortest angular difference of **130.06°**. The alternative Colle di Cadibona inlet was 8.1 m/s from 293°, yielding 6.79 m/s from 291.68° at Dego. [Native solutions, forcing and target](NATIVE_WIND.md) · [Direction and sampling audit](data/december-direction-audit.json)

## Three checks on direction

1. **Geographical orientation.** We read the fixed-velocity vectors directly on the two incoming faces in the actual field file. Their upwind geodetic azimuth reproduces 322.4° for the Mazzucca case. At the nearest Dego cell, the horizontal velocity components in UTM east and north are +0.5354 and −0.6474 m/s, respectively. They point southeast, corresponding to wind *from* the northwest. We also projected a point ten metres upwind back to longitude and latitude and computed an ellipsoidal azimuth. It agrees within 0.001° with the published local bearing. The grid convergence correction at Dego is −0.463°.
2. **Spatial sampling.** The nearest centre of the first layer is 190 m from the instrument's coordinates. Bilinear interpolation of both horizontal velocity components at the actual station coordinates yields 319.11°. Across the adjacent three-by-three cells, the largest deviation from the nearest-cell bearing is 6.13°. The 500 m mesh can miss local terrain and obstacles. Changing only the sampling location within those cells cannot explain this error.
3. **Station records and clocks.** Dego's valid OMIRL prevailing direction was 90° for four consecutive hours starting at 05:00 UTC, changing to 360° for 09:00–12:00 UTC. Cadibona reported 293° for all seven hours starting 05:00–11:00 UTC. Applying the alternate OPAS interval-end interpretation to the Mazzucca row gives 338.5°, which remains 111.5° from Dego. Across 157 overlapping rows the OPAS timestamp matches the CET interval start of a separately archived pollution measurement; this does not establish the wind sensor's exact internal averaging. OMIRL's interval wind direction is a *prevailing* bearing. Mast heights and fine-scale exposure at the sites remain insufficiently documented. [OPAS timestamp comparison](data/mazzucca-clock.json)

## An external spatial check on both hours

| UTC interval start | Dego measured | Mazzucca-forced CFD at Dego | AROME at Dego | AROME at Mazzucca | AROME at Cadibona |
|---|---|---|---|---|---|
| 5 December, 08:00 | 0.80 m/s, 90° | 0.84 m/s, 319.94° | 1.30 m/s, 117.70° | 1.54 m/s, 296.60° | 4.20 m/s, 292.03° |
| 8 December, 11:00 | 3.40 m/s, 113° | 3.34 m/s, 136.96° | 0.30 m/s, below direction threshold | 3.40 m/s, 140.33° | 2.52 m/s, 130.85° |

AROME France HD was sampled at the nearest distributed cell at each of the three station coordinates, with elevation downscaling disabled. The table gives scalar speed averaged over the two hour endpoints and the speed-weighted circular bearing. On 5 December the Dego endpoint bearings are 121° and 115°, consistent with an easterly to southeasterly wind in the local area while the two forcing sites experience west to northwesterly winds. On 8 December, AROME underestimates Dego's speed by 3.10 m/s; its interval-average speed fails the 0.5 m/s direction threshold. This comparison uses the early forecast hours stitched by the archive. Station assimilation by the provider cannot be determined from the returned product. [AROME sampling and model documentation](AROME.md)

The mismatch on 5 December can be traced to applying one station's direction across a valley in which the observations show distinct simultaneous wind directions. The native solver transmits that forcing to Dego with only a small rotation. The available evidence does not distinguish thermal circulation, local exposure, unresolved terrain or other mechanisms. Neither the regional model nor these two hours establish how frequently this pattern occurs.

## Reproduce

Use the four SHA-verified native fields and the OMIRL December station files used in [the paired December experiment](NATIVE_WIND.md). The optional capture fetches the published archive query and writes the source receipt. A second run can omit the flag to reuse the preserved archive.

```sh
python scripts/december_direction.py --capture-arome data/december-native-comparison.json \
  "$EXPERIMENT_RUNS" "$DECEMBER_CACHE" /tmp/arome-three-sites.json /tmp/direction-audit.json
cmp /tmp/direction-audit.json data/december-direction-audit.json
```
