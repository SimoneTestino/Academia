# Do local thermometers help detect calm hours?

[Wind field and station tests](../) · [Evaluation design](DESIGN.md) · [Hourly benchmark](../../../WRF/Verification/ICON/)

At Dego–Girini, the estimated speed fell below 0.5 m/s in **none of 81 observed calm hours**. The aggregate speed error did improve slightly. This is a station reconstruction using simultaneous information elsewhere and past readings, so it cannot validate an atmospheric field between stations.

## Same hours, same controls

A monthly refit uses only earlier months, starting with May–November 2025. The first verification period is December 2025 through November 2026 in UTC. A separate check covers 1–15 December 2026. Other studies have already looked at these periods. No tuning was performed on them in this experiment.

| Station | Paired hours | Previous hour in model | Add temperatures | Add wind history | Add both | Short December check, before → both |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Dego–Girini | 8,758 | 19.42% | 19.29% | 19.40% | 19.21% | 20.08 → 19.98% |
| Colle di Cadibona | 8,760 | 11.97% | 11.88% | 11.84% | 11.82% | 10.36 → 10.38% |
| Savona–Istituto Nautico | 8,760 | 13.87% | 13.87% | 13.87% | 13.89% | 11.87 → 11.71% |

Normalised error divides the sum of absolute differences by the sum of measured speeds. All zeros count. At Dego, the combined variant hit ±20% individually in 5,141 of 8,735 positive hours. Its mean absolute error fell from 0.357 to 0.353 m/s. Resampling paired UTC days gives a change of −0.0038 m/s (95% interval −0.0058 to −0.0018). In the following fortnight that interval spans zero. None of the four variants passed the complete requirements for speed, vector, direction and calms at all sites in both periods.

A simple check carries forward the last reading. This gives higher aggregate speed error at Dego (24.3%), but identifies 35 calm hours with 46 false alarms. The separate binary classifier in the combined variant, tested at probability 0.5, misses all 81 and makes two false alarms. Its Brier score of 0.00929 is slightly worse than the rolling training frequency (0.00918). Read the [common masks, signed errors, paired tests and contingency counts](data/local-state.json).

## What the temperatures describe

The [eight SIRA exports](data/temperatures.json) contain 55,096 accepted hourly means in 57,024 potential slots across Ferrania, Cairo Montenotte, Montenotte Inferiore and Monte Settepani. Site contrasts and their changes over three hours enter alongside the [original weather and wind features](../../../WRF/Verification/ICON/WEAK_FLOW.md). The history variant adds speeds and vectors two, three and six hours back and six-hour speed summaries. Missing inputs stay missing. A complete-input control at Dego keeps 6,769 hours.

Montenotte Inferiore was warmer than Ferrania in 8 of 81 calm hours at Dego and in 966 of 8,635 other paired hours. Restricting the clock to 20:00–06:00 UTC gives 5 of 40 and 738 of 3,589 respectively. These thermometers are horizontally separated. A temperature difference between them cannot establish a vertical inversion over Dego. [All four contrasts, offsets, seasons and counts](data/contrast.json) are retained.

## Reproduce

Run `python3 scripts/check.py` for a dependency-free check of the committed summaries. For a full rerun, follow the [ICON input procedure](../../../WRF/Verification/ICON/), including the warm-up months. Use its cache as `ICON`, the absolute Val_Bormida repository directory as `PROJECT`, and two empty directories as `TEMP_DIR` and `WORK_DIR`. Use the same libraries, including LightGBM 4.6.0. Checksums cover the exact input revision and floating-point estimates. A provider revision or numerical-library change requires investigation.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 scripts/thermometers.py "$PROJECT" "$TEMP_DIR" --get
python3 scripts/contrast.py "$PROJECT" "$ICON" "$TEMP_DIR"
python3 scripts/local_state.py "$PROJECT" "$ICON" "$TEMP_DIR" "$WORK_DIR" --train
python3 scripts/check.py
```

Repeat without `--get` or `--train` to check cached data and estimates. The original run also used `--overlap` with four independently archived November extracts and required exact agreement. The tests perturb the targets and verify that no concurrent or future target wind can alter the current features.

[Regional meteorological archive, Regione Liguria and ARPAL](https://ambientepub.regione.liguria.it/SiraQualMeteo/script/PubAccessoDatiMeteo.asp) · [Time convention](https://www.regione.liguria.it/pec/26-servizi-online/14279-banca-dati-meteoclimatica.html) · [Data terms](../../../../../DATA-LICENCES.md).
