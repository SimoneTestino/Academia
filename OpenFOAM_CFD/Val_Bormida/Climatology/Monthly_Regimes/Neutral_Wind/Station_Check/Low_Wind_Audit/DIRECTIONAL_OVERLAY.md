# A fixed wind-direction rule tested in a separate month

The [December spatial analysis](DECEMBER_SPATIAL.md) suggested that valley-floor observations carried information about speed while the regional weather field sometimes represented the direction contrast between Mazzucca and Dego. We specified one rule before evaluating its November performance. The output speed always equals the frozen Mazzucca-driven OpenFOAM response at Dego. For direction, use the local 10 m AROME HD bearing at Dego when its interval speed reaches 0.5 m/s and its bearing exists. Otherwise retain the current response bearing. The coefficient, threshold and behaviour in weak winds are fixed. The resulting product is a simultaneous, station-specific wind estimate that combines the two sources. Its adjusted direction is external to the solved CFD field.

## November verification and December diagnostic

| Measure | November, existing response → fixed rule | December, existing response → fixed rule |
|---|---:|---:|
| Supported station hours | 428 of 720 | 49 of 144 |
| Comparable directions | 389 | 49 |
| Mean absolute direction error | 53.69° → **39.12°** | 40.36° → **27.36°** |
| Resolved observed vectors | 391 | 49 |
| Mean horizontal vector error | 1.373 → **1.120 m/s** | 1.515 → **1.286 m/s** |
| Speed MAE, identical by design | 0.534 m/s | 0.429 m/s |
| Speed MAE / observed mean | **33.4%** | **15.7%** |
| Observed calms / correctly identified / false alarms | 4 / 0 / 2 | 0 / 0 / 0 |
| Regional directions / fallback to current direction | 400 / 28 | 47 / 2 |

On the 30 November UTC dates, the daily mean direction error decreases on 23 and increases on seven. Splitting at every missing eligible UTC hour gives 97 runs, 94 with evaluable directions. The mean direction error decreases in 62, increases in 28 and is unchanged in four. The [full scorecard](data/directional-overlay.json) lists each contiguous run, date and sample size. These runs describe continuity of coverage, rather than a classification of synoptic episodes.

A paired bootstrap resampling the ten non-overlapping three-calendar-day blocks in November (3,000 draws) gives an interval of **−22.85° to −4.87°** for the difference in mean absolute direction error, and **−0.404 to −0.080 m/s** for mean vector error. These are sample-based percentile intervals conditional on these dates and this block length. Speed and the binary classification of calms cannot change under the rule.

November precedes the December events that motivated this candidate. The earlier team had already studied November and used the Mazzucca data from that month when selecting the two baseline inflow cases. The case library and response remain fixed in this analysis and the new direction rule uses no Dego target values to set parameters. The November comparison is retrospective. December illustrates the rule on the dates that suggested it. Neither period supplies a prospective forecast test or a second validation site. AROME assimilates observations and the station-level assimilation status remains unknown. Identifying the direction near Dego still gave a mean error of 39° in November, while the project’s 20% speed target was exceeded.

## Reproduce the comparison

OMIRL supplies Dego speeds and bearings. OPAS at Mazzucca supplies the concurrent donor under the frozen interpretation of its CET timestamp as the start of the averaging hour. The same catalogue support filters and 0.5 m/s calm definition apply as in the [November station comparison](../November_Vectors/README.md) and [December check](data/december-verification.json). The script checks those source hashes before regenerating inputs. The regional data come from the nearest AROME France HD cell to Dego (44.45° N, 8.34° E, 425 m elevation). Speed is the mean of the two hourly endpoint speeds. Direction is derived from the mean of their horizontal velocity vectors. Direction scoring uses hours when the observation and both candidate output speeds are at least 0.5 m/s with available bearings. The horizontal vector score includes every resolved moving observed vector, including hours when computed speed is below 0.5 m/s.

The [paired inputs](data/directional-overlay-pairs.csv) allow exact offline replay with Python 3 and NumPy. Each row contains an eligible UTC hour, two station observables, two CFD-response values and two regional values. No fitting takes place during replay.

```sh
python3 scripts/directional_overlay.py score data/directional-overlay-pairs.csv /tmp/overlay.json
cmp /tmp/overlay.json data/directional-overlay.json
```

To reconstruct those pairs, use the November source files identified in the linked station comparison and the OMIRL December extracts documented in the [station audit](README.md). The November [weather response](data/november-arome-dego.json) and December [weather response](data/december-arome.json) are frozen for this purpose. The `url` command prints the exact request for the November archive.

```sh
python3 scripts/directional_overlay.py prepare "$NOVEMBER_OMIRL" "$NOVEMBER_OPAS" \
  "$DECEMBER_OMIRL" data ../November_Vectors/model_catalog.json \
  data/november-arome-dego.json /tmp/paired.csv
cmp /tmp/paired.csv data/directional-overlay-pairs.csv
```

Sources include Météo-France via the [Open-Meteo historical forecast API](https://open-meteo.com/en/docs/historical-forecast-api), [Regione Liguria / ARPAL](https://ambientepub.regione.liguria.it/SiraQualMeteo/script/) and [ISPRA OPAS at Mazzucca](https://opas.isprambiente.it/str_dataview_station/1043). [Open-Meteo data attribution](https://open-meteo.com/en/terms)
