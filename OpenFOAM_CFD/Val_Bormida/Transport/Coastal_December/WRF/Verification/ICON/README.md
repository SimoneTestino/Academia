# A year of hourly wind checks in and around the Bormida valley

At Dego–Girini a reconstruction based on similar hours from the preceding month gives a 14.6% error in daily mean speed. On the very same complete days its hourly error is 27.4%. Of 81 observed calm hours in the full year, this method catches none. A good daily mean can conceal a poor description of the hours when dilution is especially uncertain.

## What can be inferred at a site without an anemometer?

The first two columns of results below use no historical wind at the three check sites. In the first, the reference is the nearest ICON-2I grid point. The second uses wind-vector differences between observations at other stations and an interpolated ICON background. The final two columns require a working instrument at the target. Each column reports sum of absolute speed errors divided by sum of observed speeds. The study target is 20%. Missing hours are excluded. The lag comparison also requires a reading from the previous hour.

| December 2025 through November 2026 | Nearest grid point | Other stations | Similar hours at this site | Last reading |
| --- | ---: | ---: | ---: | ---: |
| Colle di Cadibona | 40.6% | 36.9% | 19.8% | 14.2% |
| Dego–Girini | 32.5% | 34.6% | 27.3% | 24.3% |
| Savona – Istituto Nautico | 27.8% | 28.2% | 23.6% | 15.1% |

Across 147,914 station-hours in the spatial comparison, the network correction reduces the pooled error from 45.8% to 44.2%. The gain is uneven. In particular it worsens the Dego estimate. With the station history available, similar hours reduce the pooled error to 26.2% over 145,104 station-hours. Carrying the previous observation forward gives 16.9% over 145,073 station-hours. Read [the lag panel](data/annual.json) for all methods on the exact same support. A lagged measurement is a demanding benchmark for gap filling. It cannot provide the winds at an uninstrumented location, at stack height or tomorrow.

## How to read the experiment

- [Annual design](YEAR.md) and [training windows](data/annual-support.json). Each monthly fit ends before the first hour evaluated. The winter experiment came first. Its overlapping dates are not a second independent replication. This is a retrospective reconstruction using archived weather analyses and forecasts. A combined archive can include observations in the upstream meteorological analysis. Local withholding only applies to the calculations here.
- [Monthly results](data/months.json) and [annual reductions](data/annual.json). The spatial panel withholds all three primary masts together. For other stations the station itself and close neighbours are excluded. The station and lag panels are different questions. Eligibility and sample sizes are stored per site, panel and metric. Direction is compared circularly on common resolved winds. For paired uncertainty we resample blocks of three UTC days. Among individual hours, within 20% uses only positive observed speeds. The aggregate error retains observed zeroes in the numerator.
- [Winter design](DESIGN.md) and [December results](data/skill.json). A November speed and direction fit per sector reduces the pooled speed error. In December 2025 false calm alerts increase from 316 to 879. In the first 15 days of December 2026 they rise from 180 to 536. The improvement in mean speed is insufficient to adopt this correction for weak winds.
- [Piedmont check](data/piedmont.json). At Saliceto–Bergalli the archived ICON speed is closer than WRF on 88 paired time stamps. Mean absolute error falls from 1.77 to 0.53 m/s. Only one of five reported calms is detected and eleven additional calms are false alarms. The instruments in this comparison report point values rather than Ligurian hourly means.
- [December surface comparison](../) and [3D experiment](../../../Conditioning/). The 3D fields are scored separately after projection. Station-specific corrections have not been extrapolated vertically.

## Replication

Run `python3 scripts/check.py` here for offline cross-checks of the derived tables. Recreating the primary panel requires Python 3.11+, NumPy, SciPy, pyproj, requests, fsspec with HTTP support and omfiles 1.2.0. Use a disposable cache outside the checkout. The project root in this example is Val_Bormida.

```sh
PROJECT=$(cd ../../../../.. && pwd)
WORK=$(mktemp -d)
CACHE=$WORK/cache
OUT=$WORK/results
mkdir -p "$CACHE" "$OUT"
python3 scripts/panels.py "$PROJECT" "$CACHE" "$OUT"
python3 scripts/get_icon.py "$PROJECT" "$CACHE" "$OUT" stations
python3 scripts/get_icon.py "$PROJECT" "$CACHE" "$OUT" pressure
python3 scripts/compare.py "$PROJECT" "$CACHE" "$OUT"
python3 scripts/compare_piedmont.py "$PROJECT" "$CACHE" ../data "$OUT/piedmont.json"
python3 scripts/annual_input.py "$PROJECT" "$CACHE" "$OUT" local
python3 scripts/annual_input.py "$PROJECT" "$CACHE" "$OUT" met
python3 scripts/annual.py "$PROJECT" "$CACHE" "$OUT"
```

[OMIRL / Regione Liguria and ARPAL](https://ambientepub.regione.liguria.it/SiraQualMeteo/script/PubAccessoDatiMeteo.asp) provide the station measurements. The repository records hours and hashes rather than redistributing their raw archive. [Open-Meteo](https://github.com/open-meteo/open-data) distributes ItaliaMeteo / ARPAE ICON-2I output under CC BY 4.0. The cropped arrays use the published [regular grid definition](https://github.com/open-meteo/open-meteo/blob/main/Sources/App/ItaliaMeteoArpae/ItaliaMeteoArpaeDomain.swift). Hashes refer to the decoded crops and the data available on 16 December 2026. A later source revision can change them. [Arpa Piemonte](https://www.arpa.piemonte.it/rischi_naturali/snippets_arpa_graphs/tabella_velv/) supplies the separate cross-border observations. See the [data terms](../../../../../DATA-LICENCES.md).
