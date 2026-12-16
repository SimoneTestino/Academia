# Putting the tracer response beside a measurement

At Bragno from 05 to 17 UTC on 8 December 2026 the measured oxides of nitrogen, expressed as NO₂-equivalent mass, averaged 27.60 µg/m³ under the stated unit and time convention. The Ferrania tracer run gives 0.350 µg/m³ at the reference rate. Their ratio is **1.27%**. That is a comparison between a model cell and an instrument over a particular 12 h period. This number cannot be added to a forecast of NO₂ or interpreted as a change in risk.

## What changes that percentage?

| Change one assumption | Ferrania at Bragno, 8 December |
| --- | ---: |
| 2023 time-averaged rate at a comparator plant | 1.27% |
| Same model, median of ten annual operating rates | 1.43% |
| Same rate, shift monitor timestamps by one hour either way | 1.21–1.34% |
| Same rate, 18 tagged 60 s runs | 1.13–3.14% |

The last range describes model choices, with no associated probabilities. It excludes the separate grid test. In the 5 December case the larger response there is from Cengio. The same calculation gives about 0.14%. These results apply to the tracer emitted **during** each interval. Initial inventory requires its own test.

## Numerator

1. [ARPAE Modena, 2023 report](https://www.arpae.it/it/il-territorio/modena/report-a-modena/rifiuti/inceneritore-di-via-cavazza-monitoraggio-ambientale-report-vari/sintesidatifunzionamentoecontrolloinceneritore2023#page=11), pp. 9 and 11–12, reports 62,404 kg NOₓ and 8,287 operating hours. The assumed rate is 62,404,000/(8,287 × 3,600) = 2.092 g/s. It is the lowest of ten annual mass rates in the [operating record](../../../../Observations/Stack_Scenarios/Traffic/). It gives no release permit or stack data for either candidate site.
2. Multiply each hourly passive response in s/m³ by the common g/s and by 10⁶ µg/g. The model solves transport on a geometric volume. To compare scales on a reference gas volume at 293 K and 101,300 Pa, multiply by (101,300/P) × (T/293) using the WRF pressure P in Pa and 2 m temperature T in K for the sampled cell and hour. This is an ideal-gas approximation. It differs from dry stack normalisation at 273.15 K and 11% O₂.
3. Each response is the mean in the [lowest terrain-following cell](../data/stations.json). Spatial averaging, unresolved building wakes, removal, chemistry and the uncertainty in projected wind preclude a future receptor concentration.

## Denominator

Pair the original [OPAS](https://opas.isprambiente.it/ws/) records by timestamp. Use NO₂ + (46/30) × NO on the assumed µg/m³ channels. The two masses are expressed as NO₂. Independently compare their sum to the NOₓ channel treated as ppb and converted using the reference pressure and temperature. The discrepancy metric is the sum of absolute differences divided by the summed reconstructed mass for the 12 h window. All six primary pairs are within 0.20%. The consistency check can detect unit mistakes. Channels from the same observation system are not independent samples.

The feed itself has incomplete unit and timestamp metadata. See [ARPAL's unit convention, p. 46](https://www.arpal.liguria.it/images/stories/meteo/Documenti_sito/Spezia/QAria/2018/campagne_lab_mobile/san_cipriano_2018.pdf#page=46), [Directive (EU) 2024/2881, Art. 4(8) and p. 55](https://eur-lex.europa.eu/legal-content/IT/TXT/PDF/?uri=OJ%3AL_202402881#page=55), [Italian transposition, Annex VI.C](https://www.gazzettaufficiale.it/eli/gu/2026/12/14/290/sg/pdf#page=48) and the [time convention check](../../../../Observations/Cairo_Stations/Wind_Pairing/). The primary analysis uses local winter time as interval start with a ±1 h sensitivity check. Divide **the means**, which avoids giving undue weight to a small hourly denominator. Provisional observations remain subject to revision.

## Check the calculation

From here run `python scripts/scale.py "$(cd ../../../.. && pwd)"`. This reads the [paired hours, source hashes and weather](data/sampling.json), reconstructs all sites, shifts and rates and compares them with [comparison.json](data/comparison.json). Use `--obs DIR --sequence DIR` for an additional check against the pinned OPAS capture and the directory containing the `regional` carrier. A current rolling feed cannot reconstruct a different historical window. [Scope and limitations](SCOPE.md) · [Wind and transport](../).
