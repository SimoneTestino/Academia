# Monthly observed atmospheric regimes at Dego–Girini

Three observed wind classes per calendar month describe the five complete years 2021–2025. The 36 meteorological records can be paired with the two candidate areas of Ferrania and Cengio. This yields 72 entries in the study design. The table contains measured input conditions. Monthly dispersion runs completed for these entries: **0**.

## How to reproduce

Install the dependencies in the research backend and Shapely for the parent wind parser. Run these commands from this directory. The CSV extracts stay in a cache outside version control.

```sh
export BORMIDA_HISTORY_CACHE="$PWD/../cache"
python ../acquire.py --from-year 2021 --to-year 2025
python acquire_weather.py "$BORMIDA_HISTORY_CACHE"
python regimes.py "$BORMIDA_HISTORY_CACHE" replay.json
python verify.py --table replay.json --cache "$BORMIDA_HISTORY_CACHE"
cmp replay.json monthly-regimes.json
```

The published reference retains the SHA-256 of all fifteen input extracts. The provider may revise its historical series. The stand-alone offline command `python verify.py` checks the frequency denominators, ranks, sample dates and case inventory. Passing the cache also recounts measured wind classes and independently re-reads the coincident observations reported for all 36 selected hours.

## Wind roses for both stations

Each month in the [frequency table](wind-rose.json) contains classified hourly counts for eight 45° wind-origin sectors and calm, pooled across 2021–2025 UTC. Each percentage uses the sum of those nine counts at the selected station. The annual rose pools the counts before division. Dego contributes 40,326 classified hours and Colle di Cadibona 42,296, each out of 43,824 calendar hours. Source digests are ordered by year within each station.

From this directory, install the [geographical dependencies](../../Geography/requirements.txt) and run:

```sh
export BORMIDA_HISTORY_CACHE="$PWD/../cache"
python ../acquire.py --from-year 2021 --to-year 2025
python wind_rose.py --archive "$BORMIDA_HISTORY_CACHE" --out replay-rose.json --check
cmp replay-rose.json wind-rose.json
```

The check compares all 216 class counts and the calendar-hour totals for all 24 station–month combinations. A changed export digest is reported separately. The final byte comparison also checks the ten source digests. The files retain the provider's original accepted-hour and missing-value flags in the local archive.

## Interpretation

ARPAL's hourly archive supplies mean speed, prevailing wind direction **from** true north, air temperature in °C and mean solar irradiance in W/m². The start of each hourly interval is UTC. We retain provider-accepted data, distinguish calm below 0.5 m/s, accept 360° as north, and flag zero and negative directional codes for non-calm winds. Eight non-overlapping 45° sectors and calm form nine possible classes. The three most frequent are ranked each month. Percentages use all classified hours including calm. The full class histogram records the hours outside the leading three.

Each displayed meteorological state is one real observation. Within its wind class the algorithm selects a joint hour close to the medians of speed, temperature, irradiance and bearing offset from sector centre. Each squared deviation is divided by the squared interquartile range with a floor of 0.1 m/s, 1 °C, 25 W/m² or 5°. Calm has no bearing. Equal scores favour the earliest UTC hour. The empirical quartiles and available joint hours accompany each representative. The simultaneous wind at the pass, where available, describes spatial variability. It does not impose a boundary condition on the valley.

Dego has 43,673 valid hourly speeds, 40,326 classifiable winds, 43,734 temperatures and 38,917 irradiance observations out of 43,824 expected hours. Solar observations begin on 22 July 2021. Wind frequencies use all classified winds regardless of radiation coverage; joint representatives use the smaller coincident sample. Regimes describe one observed location over five years. A valley-wide forcing requires vertical profiles, surface fluxes and independent validation. Global irradiance alone does not determine atmospheric stability or cloud cover. A calm hour cannot prescribe a uniform direction.

For the neutral-wind calculations a simultaneous, non-calm pass bearing is required. In July the two initial non-calm Dego representatives lack a pass speed, while the initial calm Dego representative has a simultaneous 0.1 m/s observation at the pass, below the direction threshold. Each remains the primary observation in the catalogue. For each July calculation the next eligible observation from the same month and Dego wind class is selected from the **original** distance ranking. In all three cases it is the second-ranked hour. Fields named `forcing_alternative` record the actual hour, both wind observations, temperature, irradiance, rank and distance scores. Frequencies and the set of 36 monthly classes are unchanged.

Data attribution: ARPAL / Regione Liguria, OMIRL. Sources and public access terms are available in the [ARPAL archive guide](https://www.arpal.liguria.it/tematiche/meteo/servizi-agli-utenti.html) and the [Dego–Girini station record](https://ambientepub.regione.liguria.it/SiraQualMeteo/script_annali/StazioneCMIRL.asp?stazione=ME00338). Source code is covered by the backend [MIT licence](../../LICENCE-CODE).
