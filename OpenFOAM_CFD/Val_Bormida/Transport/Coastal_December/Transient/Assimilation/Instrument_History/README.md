# Why do calm hours almost disappear at Dego?

The change is visible in the regional observations themselves. At Dego–Girini, across identical January–November calendar slots, **the share below 0.5 m/s fell from 19.95% to 0.78%**. The mean speed changed from 1.87 to 1.92 m/s. A model can reproduce that mean and miss almost every calm. The [local temperature and history test](../Valley_Weather/) illustrates the problem on held-out hours.

## What was recorded

We used [Regione Liguria's hourly archive](https://www.regione.liguria.it/pec/26-servizi-online/14279-banca-dati-meteoclimatica.html) with the network's speed and direction identifiers. We accepted nonnegative speeds carrying the provider's valid flag. An hour with no valid speed is absent from both numerator and denominator. Direction codes outside 1–360 retain their own counts.

Each row uses the same 7,902 UTC calendar hours at Dego in every year. We excluded 29 February and set aside 2024 to examine when the change occurred. The counts in the middle rows are exact reported values in m/s.

| Dego–Girini | 2021–23 | 2025–26 |
| --- | ---: | ---: |
| Valid station-hours on the matched calendar | 23,706 | 15,804 |
| 0.0 | 759 | 31 |
| 0.1 | 777 | 0 |
| 0.2 | 900 | 2 |
| 0.3 | 1,107 | 7 |
| 0.4 | 1,186 | 84 |
| All below 0.5 | 4,729 | 124 |
| Exactly 0.5 | 1,189 | 258 |

Clamping low values to 0.5 m/s would have created a pile-up at that value. Its frequency also fell. A [scan over calendar dates](DESIGN.md) puts the largest change in the ≤0.2 share of sub-1 m/s hours at 10 July 2024. The preceding 90 days had 200 such records in 753 low-speed hours, the next 90 days had none in 636. This identifies a window to check against station logs. The scan does not date a maintenance intervention.

## What survived comparison with other instruments

* The [153 archive windows](data/receipts.json) contain 875,034 accepted hourly speeds at 19 stations from January 2021 through November 2026. Within each station, 17 have enough shared calendar slots for the five-year comparison. Frequencies fall at **17 of 17**, including all eight eligible stations outside the original nine. Their equal-station mean falls from 12.48% to 2.67%. Genova Centro Funzionale and Arenzano Cambiaso lack five-way support. The stations share weather and processing and should not be counted as independent replications.
* The [summer comparison](MAXIMA.md) reads 51 additional station-summer files. Of 111,178 mean speeds that can be cross-checked, all agree with the separate exports. There are 104,553 pairs of means and maxima. Monte Settepani has no reported maximum in these extracts, with three explicit empty-channel labels. The other 16 sites each pass the support tests.
* When the month and distribution of recorded hourly maxima match in summers 2023 and 2025, the equal-station frequency below 0.5 m/s falls from **8.74% to 1.15%**, with declines at all 16 sites. At Dego the matched rates are **10.51% and 0.70%** on a common weight of 1,598 hours. Requiring at least five observations on both sides of each stratum yields 13 declines, three ties and no increase across the network. The maximum comes from the same instrument. Different within-hour persistence can produce different means at equal maxima.
* A repeat 2023 export for Colle di Cadibona contains 16 more usable hours and one changed common reading for each channel. The nine-station total is 460,324 in this retrieval and 460,308 in the earlier one. The [earlier extraction check](data/earlier.json) preserves the direction of the calendar comparison at all 17 sites. The current [results](data/change.json) keep both missingness and monthly speed bins visible.

## Evidence still needed

The [2022 ARPAL inventory](https://www.arpal.liguria.it/files/GARE/2022/Manutenzione_reti/Allegato_2_Anagrafica.pdf#page=3) lists an optical pulse anemometer at the registered Dego location. Pages 2, 3 and 7 give the site, sensor count and code legend. The [maintenance schedule](https://www.arpal.liguria.it/files/GARE/2022/Manutenzione_reti/Allegato_3-Programmi_e_tempi_manutenzione_preventiva.pdf#page=4) describes planned checks. Neither document establishes the model installed in July 2024 or the dates of service. The [equipment register](data/equipment.json) retains coordinate mismatches and unlocated entries.

To separate weather from measurement effects, compare raw sub-hourly observations with the averaging and quality-control settings on the dates identified. Ask for the mast configuration and service logs. A calibrated independent instrument at the same height and exposure would address low-speed response directly. No correction was applied to the archive or to any model score.

## An independent daytime record

The [wind tables for La Filippa](Independent_Wind/README.md) add 72 daytime windows in Cairo Montenotte. They let us test which station follows changes of the wind axis across dates. They provide no information about calm nights or individual hours in December 2026.

## Reproduction

Run `python3 -B scripts/check.py` for a local check of the committed summaries. Full extraction uses Python 3.11 or later with NumPy, pyproj and PyMuPDF, plus curl. Use a private, persistent data directory outside the repository. The `--get` switches request missing records only. Omit them to repeat offline.

```bash
set -eu
project="$(cd ../../../../.. && pwd)"
mkdir -p "$CACHE"/{nine,icon,additional,pairs,summer,summer-extra,documents}
python3 -B scripts/records.py "$project" "$CACHE/nine" "$CACHE/icon" \
    "$CACHE/additional" "$CACHE/pairs" --get
python3 -B scripts/equipment.py "$project" "$CACHE/documents" --get
python3 -B scripts/transition.py "$CACHE/pairs"
python3 -B scripts/summer.py "$project" "$CACHE/summer" \
    "$CACHE/summer-extra" "$CACHE/pairs" --get
python3 -B scripts/peak_compare.py "$CACHE/pairs"
python3 -B scripts/check.py
```

The published summaries omit the raw files and temporary URLs. A changed provider response stops the exact comparison. Inspect flags, intervals and checksums before recording a new baseline. To repeat the optional version sensitivity, pass `--earlier /path/to/earlier-export` to `records.py` if the earlier `ME00200_2023.csv` and its receipt are available, then pass `--earlier` to `transition.py`. The main comparison can run without that earlier copy.
