# Wind across the two valley branches in 2024

Can the shape of the valley explain why winds at Dego and Saliceto differ from winds at the Cadibona pass? We tested a limiting case of forced channeling. The candidate retains the component of the pass wind parallel to the local valley axis. It does not fit the measured directions or speeds. Other mechanisms, including along-valley pressure gradients and thermal circulations, can produce different or even opposite flow. [Whiteman & Doran, 1993](https://doi.org/10.1175/1520-0450%281993%29032%3C1669%3ATRBOSS%3E2.0.CO%3B2)

## Site and time matching

A quadratic surface fitted to the 100 m regional terrain mosaic within 2 km of each anemometer gives the direction of lowest curvature. After correcting UTM meridian convergence the axes are 75.4°/255.4° at Dego and 144.9°/324.9° at Bergalli. Radii of 1 km and 3 km are reported as geometric sensitivities. The radius follows the local four-cell scale of the 500 m CFD grid and was specified before calculating wind errors. Within the shorter radius the axis at Dego turns by 30°, which limits the usefulness of a single orientation. [Terrain and native wind vectors](data/channeling-geometry.json)

The study covers calendar 2024. Five hours previously used for individual native-field comparisons are excluded. Of the 8,784 possible UTC hours, 8,293 have observations accepted at both valley sites and usable forcing at the pass. The primary comparison matches a Bergalli instantaneous sample at hour end to Dego and Cadibona means over that hour. A repeat at hour start is supplied. The analyses in both directions use the same pairs. Exchanging the donor and receiver does not create independent replications. Some periods at Dego have a known change in the distribution of low reported speeds. Both halves of the year are available separately in the results. [Hourly station sources and quality flags](README.md) · [Coverage and scores](data/channeling-2024.json)

We also sampled the original native OpenFOAM fields from all 28 catalogue episodes dated 2021–23 at both stations. We exclude later fields. For each of 7,241 supported hours with moving pass wind, we transfer the nearest available inlet direction within 22.5° and rotate and scale the complex horizontal response relative to the measured pass wind. Identical-distance fields are averaged after deduplication by native velocity hash. The archive had previously been constructed using the full multiyear record. This is a retrospective test using held-out wind measurements as prediction targets, with dedicated spatial verification at Bergalli. The 7,241 reconstructions use 28 CFD solutions. Each original field was a steady neutral solve with the limitations reported in the [numerical audit](NATIVE_WIND.md).

## Results

| On the same 7,241 hours | Dego speed MAE (m/s) | Bergalli speed MAE (m/s) |
|---|---:|---:|
| Unchanged pass wind | 3.207 | 3.796 |
| Neutral CFD forced at the pass | 2.722 | 3.256 |
| Neutral CFD projected along the terrain axis | 2.071 | 2.916 |
| Simultaneous wind measured on the other valley branch | 1.028 | 1.028 |
| Other-branch measurement transferred by CFD speed ratio and rotation | 1.038 | 1.008 |

Projecting the neutral CFD wind along the Dego axis reduces speed error, yet the directional error on the identical 3,667 moving hours increases from 65.3° to 85.8°. The projected field recovers 14 of 745 calm hours and issues 268 false alarms. The unprojected field recovers none and issues two false alarms. A lower speed error alone would therefore give a misleading impression of the improvement.

The second check uses the simultaneous measurement on the other valley branch. It scales that wind by the modeled target-to-donor speed ratio and rotates it by the modeled bearing difference. At Dego the direction error rises from 54.0° to 55.9° on 3,840 jointly moving hours. The transfer detects 34 additional calms and raises 171 additional false alarms. At Bergalli speed MAE improves by 0.020 m/s, while the direction error rises from 54.5° to 56.2° on 4,008 jointly moving hours. The speed NMAEs of the transferred winds are 53.6% and 84.9%, respectively. Neither candidate meets the project's requirement for a reliable local wind prediction. The simultaneous valley measurement is a useful reference wherever it exists. These data cover separate branches with distinct exposure and sensor products, and the results do not extend the December Mazzucca comparison.

## Reproduction

The retained [geometry and native station vectors](data/channeling-geometry.json) allow a replay of every hourly score without rerunning the solver. Use the independent ARPA Piemonte Bergalli deliveries described in [the acquisition record](README.md) and verified OMIRL 2024 speed/direction exports for ME00200 and ME00338. Dati forniti dall’Agenzia Regionale per la Protezione Ambientale del Piemonte. The terrain is the Regione Liguria and Regione Piemonte mosaic identified by its SHA-256. Hourly OMIRL wind is provided by ARPAL/Regione Liguria.

```sh
python scripts/terrain_channeling.py score "$OMIRL_HISTORY" "$BERGALLI_2024" \
  data/channeling-geometry.json /tmp/channeling-2024.json
cmp /tmp/channeling-2024.json data/channeling-2024.json
python scripts/test_terrain_channeling.py
```

To reconstruct the axes and transfers from the terrain and native fields, use the same NumPy, rasterio and pyproj environment as the wind package.

```sh
python scripts/terrain_channeling.py geometry "$DTM_100M" "$REFERENCE_RUNS" \
  ../../assets/index.json data/bergalli-native-fields.json /tmp/channeling-geometry.json
```
