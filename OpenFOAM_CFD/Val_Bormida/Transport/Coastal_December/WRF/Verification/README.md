# How well does reconstructed surface wind transfer to another station?

The valley reference improves the wind-speed estimate at Dego–Girini on all five later days. The same change worsens the estimate at Colle di Cadibona on all five. At Dego a direct reading from Mazzucca is even closer on average but reports 33 calms where Dego registers none. There is no single correction we can apply across the valley on that evidence.

These are checks of weather data at instrument locations. A separate [3D experiment](../../Conditioning/) uses independent checkpoints in a pressure projection and carries an inert tracer over the terrain. The [longer ICON-2I study](ICON/) asks whether the results survive a change of season, model and training window.

## Later observations

All three stations below were withheld jointly from the regional adjustment. The development window covers 5–8 December 2026 UTC. The [internal protocol](PROTOCOL.md) was written before scoring 9–13 December. These five days test transfer to later hours. They are too few to establish an annual skill level.

| 9–13 December, each with 120 wind-speed pairs | WRF native | Regional reconstruction | With Mazzucca | Days improved by adding Mazzucca |
| --- | ---: | ---: | ---: | ---: |
| Dego–Girini | 2.569 | 2.598 | 2.014 | 5 of 5 |
| Colle di Cadibona | 1.884 | 1.754 | 2.103 | 0 of 5 |
| Savona – Istituto Nautico | 1.607 | 1.114 | 1.103 | 4 of 5 |

Values are mean absolute errors in m/s. The reconstruction uses observations from the same hour. It answers a retrospective question. The native forecast is a separate benchmark. The regional calculation uses the other instruments in the [OMIRL inventory](../Network/) with terrain and distance weights. At each hour weak or missing directions are excluded. The code injects artificial values at the withheld targets and fails if any of them changes the reconstruction. It checks all distances to a 1 km exclusion zone and uses actual local ground heights on the shared mesh. For example, the model surface under the Cadibona instrument is about 87 m below the listed elevation. A 10 m wind on this grid can miss an exposed pass.

One Mazzucca observation is missing in the later test. The [strictly paired comparison](data/paired.json) therefore has 119 speeds. For Dego, the errors on these hours are 2.598 m/s for the regional estimate, 2.009 with the valley reference and 0.807 using Mazzucca alone. Directions are compared only on the 81 common hours with an observed bearing and all four vectors resolved. The 119 speed observations include no calm at Dego. A zero count of missed calms in these hours cannot demonstrate detection.

## Reading the files

* [Complete scores](data/scores.json) include shifts of the OPAS labels by one hour either way, direction, vector error, matched counts, each UTC day and the change when a day is removed. [Development scores](data/development.json) reproduce identically in the longer run. Comparisons use unrounded values, with an absolute tolerance of 10⁻¹² m/s on the inclusive 20% boundary. For example, 4.2 versus 3.5 m/s qualifies.
* Normalised mean absolute error is ∑|model − observed| / ∑observed. It is not the fraction of poor predictions. `within20` counts positive observed speeds within a relative tolerance of 20%. Calms are speeds strictly below 0.5 m/s. Unknown weak-wind directions are not treated as north. Circular bearing differences use the shorter arc.
* [Piedmont](data/piemonte-scores.json) is a separate check. Twelve station feeds were inspected and eight met the mast-height rule. The retained 685 of 960 candidate speeds are valid hour-mark samples. They must not be pooled with Ligurian hourly averages. Missing intervals are not filled. The [Piedmont comparison](ICON/data/piedmont.json) repeats this check with a second weather field.

### Reproduce

From this directory use Python 3.11+ with NumPy, SciPy, pyproj and h5py. The check of released summaries and numerical conventions is offline.

```sh
python3 scripts/check.py
```

For a fresh replay, download the source hours directly from the archive. Use a disposable working directory. `stations.json` below is the full 96-hour network, not the two-hour public extract. The optional WRF retrieval replaces the surface crop in the work directory. Its 121 endpoint hashes are checked on use.

```sh
ROOT=$(cd ../../../.. && pwd)
WORK=$(mktemp -d)
mkdir -p "$WORK/check"
cp data/valley.json data/piemonte-window.json data/surface.npz data/wrf.json "$WORK/check/"
python3 ../Network/scripts/network.py "$WORK/observations" "$WORK/stations.json"
python3 scripts/acquire_window.py "$ROOT" "$WORK/observations-later" "$WORK/check" --provider omirl
python3 scripts/skill_check.py "$ROOT" "$WORK/stations.json" "$WORK/check" --development-only
python3 scripts/skill_check.py "$ROOT" "$WORK/stations.json" "$WORK/check"
python3 scripts/same_hours.py "$ROOT" "$WORK/stations.json" "$WORK/check"
python3 scripts/piemonte_window.py "$ROOT" "$WORK/check"
```

Compare `paired.json` (including the ordered sample hashes) before interpreting deviations. Provider edits can change the record. The [WRF receipts](data/wrf.json) and surface crop are derived from the [University of Naples Parthenope archive](https://data.meteo.uniparthenope.it/), IODL 2.0. The optional `--provider wrf` download needs HTTP range support. The local station service is the [Regione Liguria / ARPAL historical archive](https://ambientepub.regione.liguria.it/SiraQualMeteo/script/PubAccessoDatiMeteo.asp). The [ISPRA OPAS Mazzucca feed](https://opas.isprambiente.it/str_dataview_station/1043) and [Arpa Piemonte wind feed](https://www.arpa.piemonte.it/rischi_naturali/snippets_arpa_graphs/tabella_velv/) roll forward. Use the retained date-limited extracts for these comparisons. OPAS times are treated as CET interval starts, an assumption tested separately. The [attribution file](../../../../DATA-LICENCES.md) distinguishes station terms from the code licence.
