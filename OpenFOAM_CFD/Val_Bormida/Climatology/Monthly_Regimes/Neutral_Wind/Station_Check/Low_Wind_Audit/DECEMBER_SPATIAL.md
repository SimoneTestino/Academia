# Does the regional wind contrast explain part of the direction error at Dego?

We tested whether the difference between the regional wind at Dego and at Mazzucca helps reconstruct the wind at Dego. The interval is 5–10 December 2026 UTC. This retrospective diagnostic uses concurrent measurements and the same periods as the [December station verification](data/december-verification.json).

## Fixed comparison

The background is Météo-France AROME France HD at 10 m, distributed by Open-Meteo. The nearest grid cells are 44.45° N, 8.34° E at 425 m for Dego and 44.38° N, 8.28° E at 353 m for Mazzucca. Endpoint speeds are averaged for comparison with the hourly mean. Direction is obtained from the two endpoint vectors. The station reports an hourly scalar wind speed and a provider direction, so the resulting speed and bearing describe an approximate hourly vector. The analysis adds the measured-minus-modelled vector at Mazzucca to the background vector at Dego, with a fixed coefficient of one. No coefficient or direction is fitted to the Dego measurements. The method uses the same vector and calm treatment as the [2024 regional-weather comparison](AROME.md). A non-zero donor speed below 0.5 m/s does not supply a directional correction. An exactly zero donor supplies a zero vector.

OMIRL timestamps are UTC interval starts. The frozen OPAS Mazzucca extract uses the December CET-start interpretation established in the notebook. Its 120 provider-hour records yield 119 matched intervals inside the six UTC days. Spatial correction is available on 87 of those intervals. The frozen CFD catalogue and its original direction rules give 49 hours on which all four methods can be compared. The 49 CFD speeds and all of their aggregated metrics are checked against the public December scorecard on every execution.

## Results at Dego

| Method | Speed MAE, 49 common hours | Normalised MAE | Direction MAE, 45 common moving hours | False calms in 49 hours |
|---|---:|---:|---:|---:|
| Direct Mazzucca observation | 0.476 m/s | 17.4% | 40.43° | 0 |
| Current Mazzucca-driven CFD response | 0.429 m/s | 15.7% | 41.46° | 0 |
| Regional model at Dego | 1.291 m/s | 47.2% | 27.70° | 2 |
| Regional model plus Mazzucca vector correction | 1.351 m/s | 49.4% | 23.48° | 3 |

The direction comparison uses the intersection on which every method and the instrument has a resolved bearing and speed of at least 0.5 m/s. Including each method’s own moving hours changes the denominator and the angular scores. There were no observed calms at Dego during the six days. On the broader set of 87 hours eligible for correction, MAE was 1.299 m/s for the spatial analysis, 0.936 m/s for the regional model and 0.557 m/s for the measured wind at Mazzucca. Angular errors on 76 jointly moving hours were 25.44°, 30.49° and 62.84° respectively. The regional model alone covered all 144 Dego intervals, with a speed MAE of 0.767 m/s.

At 08:00 UTC on 5 December, the observed speed and origin at Dego were 0.8 m/s from 90°. The native OpenFOAM solution gave 0.84 m/s from 319.94°. The spatial analysis gave 2.06 m/s from 106.33°. At 11:00 UTC on 8 December, Dego recorded 3.4 m/s from 113°, the native solve gave 3.34 m/s from 136.96°, and the spatial analysis gave 0.19 m/s. At this last speed its direction is below the study’s scoring threshold.

The spatially varying regional wind contains information about the direction difference on 5 December. Correcting both components with a unit-gain vector update worsens speed substantially over the full common set and introduces false calms. We retain this result as a diagnostic. Testing separate treatments for direction and speed would require a distinct verification period. The source archive does not identify whether the individual stations entered AROME’s assimilation. The scores concern a simultaneous reconstruction at one station over six days.

## Reproduction

The result includes station-input checksums and a hash of the meteorological coordinates and values. The [frozen AROME response](data/december-arome.json) is provided for exact replay. The API includes changing server timing metadata outside the scientific digest. From this directory use Python 3 and NumPy, together with the OMIRL files obtained by the [December download recipe](README.md).

```sh
python3 scripts/december_spatial.py data /tmp/bormida-december-observations \
  data/december-arome.json ../November_Vectors/model_catalog.json /tmp/december-spatial.json
cmp /tmp/december-spatial.json data/december-spatial.json
python3 scripts/december_spatial.py --url
```

[Scores and individual native-hour comparisons](data/december-spatial.json) · [AROME archive, Open-Meteo](https://open-meteo.com/en/docs/historical-forecast-api) · [Attribution and data terms](https://open-meteo.com/en/terms) · [OPAS, Mazzucca](https://opas.isprambiente.it/str_dataview_station/1043)
