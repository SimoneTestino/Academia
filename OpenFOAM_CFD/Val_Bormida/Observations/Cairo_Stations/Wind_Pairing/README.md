# Wind and air quality in Cairo Montenotte

How different is the air at Mazzucca during hours with very little wind? The wind and concentration observations here come from the same station and the same labelled OPAS hour. The analysis describes existing conditions. It cannot attribute a concentration to a particular plant.

| Period, 2026 | Wind below 0.5 m/s | Wind at least 0.5 m/s | Median benzene in the two groups | Median NO₂ in the two groups |
| --- | ---: | ---: | --- | --- |
| November | 85 h | 635 h | 1.39 and 0.72 µg/m³ | 11.90 and 11.61 µg/m³ |
| 1–13 December | 104 h | 208 h | 2.59 and 1.195 µg/m³ | 18.965 and 17.70 µg/m³ |

The December feed covers 1–14 December, with every slot on 14 December empty. Values are first-level records from ARPAL via ISPRA OPAS. Medians retain intermediate precision for replication. The extra digit in the median of an even number of observations is arithmetic.

## Checks on the contrast

* In November, the benzene median was higher in calm conditions in each of 15 comparable clock hours. The corresponding result for December was 17 of 17. The range of the median difference after omitting one date at a time was +0.55 to +0.74 µg/m³ in November and +1.275 to +1.44 µg/m³ in December. Hours are serially dependent. These are sensitivity tests, not confidence intervals.
* Within individual dates, 7 of 10 eligible November dates and all 8 eligible December dates had higher median benzene in calm hours. Emission schedules, atmospheric stability, location, wind direction and season all may contribute. NO₂ gives a weaker and less consistent contrast.
* Comparing the two ISPRA channels on 701 paired November benzene observations gives a median gap between calm and other hours of 0.663 µg/m³ in the historical export and 0.665 µg/m³ in the rolling feed. Both channels can originate with the same instrument. This checks processing and coverage. The most incomplete series is Bragno NO₂ with only 249 paired November slots in the historical channel.
* [All comparisons](data/contrasts.json) also include Bragno and Villa Sanguinetti using **wind at Mazzucca**, common valid hours, eight fixed direction classes, an intermediate band and wind of 2 m/s or more. Read the [design](DESIGN.md) and [channel audit](data/channel-audit.json) before comparing locations.

## Reproduce

Run from this directory with Python 3.11 or later and NumPy.

```sh
python -B scripts/compare.py
python -B scripts/archives.py
python -B scripts/check.py
```

The [paired extract](data/pairs.json) records OPAS column names, times, status counts, source hashes and feed URLs. The 384 overlapping labels per station agree for all selected fields. Earlier snapshots take precedence. [November archive](data/november-archive.json) retains the six concentration series from the [historical export](../opas-2021-2026.json), including gaps. Raw extracts are attributed to ARPAL via ISPRA under [IODL 2.0](https://www.dati.gov.it/content/italian-open-data-license-v20). Station records give the pollutant units for [Mazzucca](https://opas.isprambiente.it/str_dataview_station/1043), [Bragno](https://opas.isprambiente.it/str_dataview_station/1044) and [Villa Sanguinetti](https://opas.isprambiente.it/str_dataview_station/1187).

To verify saved originals, run `python -B scripts/pair.py FIRST LATER` with 1043.json, 1044.json and 1187.json in FIRST and mazzucca-opas.json, SV-BRAGNO-MONTENOTTE.json and SV-CAIRO-SANGUINETTI.json in LATER. The feeds roll forward. A new download will not reproduce these historical snapshots. Use `python -B scripts/archives.py --source ZIPS` with the original OPAS archives named by station ID. The programs fail on a changed interval or fingerprint.
