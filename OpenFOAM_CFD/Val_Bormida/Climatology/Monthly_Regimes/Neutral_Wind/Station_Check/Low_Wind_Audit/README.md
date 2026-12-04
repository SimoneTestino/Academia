# Low winds at Dego–Girini

This audit asks whether the sharp reduction in reported low winds is visible in the original observations, whether other stations changed at the same time and which overnight conditions the archived neutral model reproduces. A calm hour means an accepted hourly mean wind **strictly below 0.5 m/s** at Dego. Speed counts include observations without a usable direction.

![Observed monthly calm frequencies and exact low-speed bins](assets/dego-wind-record-en.png)

[Figura in italiano](assets/dego-wind-record-it.png) · [Station checks and earlier model validation](../README.md) · [Project map](../../../../../.system/ai/CICERONE.md)

## Observational change

On identical January–October calendar slots, the proportion of calm hours at Dego fell from **19.30%** in 2021–23 (3,712/19,230) to **0.81%** in 2025–26 (104/12,820). Mean speed on these same samples was 1.93 and 1.94 m/s. Comparing means alone loses most of the change at the bottom of the distribution. After 09:00 UTC on 9 July 2024, 2,348 consecutive recorded speeds were at least 0.4 m/s. The next reported speed below 0.4 was 0.3 m/s on 15 October. Exact 0.5 m/s, missing hours, flag counts and each bracket can be inspected separately. These dates describe the observations. The instrument and processing history obtained so far does not establish a cause. [Hourly reconstruction and source digests](data/raw-audit.json)

The network comparison uses coincident UTC hours, and an additional intersection across the three years 2023–25. The historical Bergalli comparison is at **daily** resolution, matching days with accepted published values against complete 24-hour days at Dego. Its daily count of calm minutes uses the provider’s 0.3 m/s threshold. [Paired records, quality classes and counts](data/neighbors.json)

Summer hourly mean and maximum speeds at Dego and Cadibona provide a second check. Both quantities were available at both stations on 1,715 identical calendar slots in each summer. For August, conditioning on a common distribution of *exact* hourly maximum speeds gives the following calm frequencies. Reference weights use the smallest available hour count across the three years in each maximum-speed bin. One site’s reference distribution differs from the other site’s. The maximum and mean share a station, so this check cannot establish a change of instrument or processing. [Mean–maximum analysis, counts and standardisation](data/maxima.json)

| Station | August 2023 | August 2024 | August 2025 | Total reference weight |
| --- | ---: | ---: | ---: | ---: |
| Dego–Girini | 14.57% | 0.99% | 1.12% | 446 |
| Colle di Cadibona | 0.83% | 0.00% | 0.00% | 459 |

A complementary check compares 10 July–31 December in each year under a common distribution of weather at a separate wind station. It groups by month, six-hour UTC period, reference speed and wind-from quadrant. With Monte Settepani as reference, 100 strata had at least five observations in each year. Under common weights, Dego’s low-wind frequency was 26.39%, 1.02% and 0.82% in 2023, 2024 and 2025. With Stella–Burdone the estimates were 31.16%, 1.13% and 0.89%. The observed reference-wind mix therefore explains little of the decrease on this shared support. Local atmospheric stability and instrument history remain unresolved. [Stratification, weights and sensitivity checks](data/matched-weather.json)

## Additional station coverage

Across nine OMIRL anemometers in the extended terrain-map rectangle, the 63 exports contain **460,308 accepted wind-speed station-hours** in January 2021–November 2026. A calendar hour observed at several stations contributes once at each site. The nine Piemonte VELV stations cover **16,621 accepted daily mean station-days** over the same period. Their quality flags and daily duration below 0.3 m/s are recorded separately. Their daily observations cannot identify individual hourly calms. [Liguria hourly inventory](data/regional-wind.json) · [Piemonte daily inventory](data/piemonte-daily.json)

For the same 70-day calendar window (10 July–17 September inclusive), the nine Ligurian sites together reported hourly mean wind speeds **at or below 0.2 m/s** in 839 of 15,079 station-hours in 2023, 79 of 15,114 in 2024 and zero of 14,657 in 2025. The per-site denominators and both 70-day windows are retained. The change in very low reported values extends beyond Dego; its cause has not been established. [Station-level July windows](data/regional-wind.json)

The Cairo–Strada Ferrere Cumulus export contains 4,311 minute wind-speed readings from 8–11 June 2026. On the 66 shared UTC hours with all 60 minutes available, 47 Ferrere means were below 0.5 m/s, while Dego and Cadibona each had zero. Ten consecutive fully observed hours were available on none of the defined nights. The old Cumulus 3.24.2 graphs encode local wall time; using UTC instead is retained as a sensitivity check. The newer Rete LIMET chart returned an empty array for its 4 November–4 December 30-day view. Consequently the retrieved products have zero five-station November hours when Ferrere is added. No inference about unobserved days or about the sensor follows. [Ferrere series and three-site comparison](data/ferrere.json) · [Dated chart record](data/ferrere-chart.json) · [Rete LIMET station chart](https://retelimet.centrometeoligure.it/grafici/230)

## Overnight tests

The January 2024 and November 2026 windows start at 20:00 UTC and end at 06:00 UTC the following morning. All 59 calendar windows wholly within a month are enumerated. A sustained calm requires at least three consecutive calm hours. A control requires ten observed hours above or equal to the threshold. Incomplete and mixed windows have separate labels. The retrospective assessment uses nights beginning on the 16th or later, and the pass-driven diagnostic also excludes windows overlapping a date used to choose the native fields. This split has no claim to being a previously unseen prospective trial. [Episode list, support, temperature contrasts and model scores](data/nights.json)

| Observations and compared predictions | Supported assessment | Result |
| --- | --- | --- |
| January 2024, Dego, Cadibona forcing | 124 hours, 60 observed calms | The pass-driven neutral catalogue missed all 60. Its speed MAE was 5.04 m/s. |
| November 2026, Dego, joint northwesterly forcing | 41 hours, zero observed calms | Direct Mazzucca speed MAE was 0.561 m/s, scaled neutral speed MAE was 0.527 m/s. Among 38 usable directions their angular MAEs were 69.8° and 73.7°. This subset cannot measure calm sensitivity. |
| November 2026, simultaneous observations at Dego, Cadibona, Mazzucca and Bergalli | 37 common UTC intervals under the CET/start assumption, 28–30 November | Dego and Cadibona each recorded zero calms, Mazzucca three and Bergalli 23. No interval combined sub-threshold readings at all four sites. The two partially covered nights supply five of ten required hours each. |

The full four-station table reports all three OPAS clock interpretations, first on each interpretation’s available hours and then on a common set of 36 hours under end-of-interval matching. ARPA Piemonte documents a reading taken at the expiry of the hour; its real-time speed is a point sample. The primary pairing uses that sample at the end of the Ligurian hourly averaging interval. Pairing instead at the start gives 36 intervals under CET/start (35 common across the three OPAS interpretations). Missing values are excluded; a missing direction does not exclude a valid speed from this observational comparison. These records are distinct from the daily historical dataset. [ARPA Piemonte real-time guide, pp. 1–2](https://www.arpa.piemonte.it/rischi_naturali/document/Guida_alla_lettura_dei_dati_dati_in_tempo_reale.pdf#page=1) · [Four-station overlap and clock sensitivity](data/simultaneous.json) · [Monitoring network identifiers](../wind-observations-it.md)

The pass had mean winds of 7.73 and 7.43 m/s on the January nights starting on the 17th and 19th respectively. The corresponding Dego means were 0.47 and 4.85 m/s. The available temperatures at Ferrania, Cairo, Montenotte and Monte Settepani describe simultaneous **surface observations at different locations**. Their spatial contrasts do not measure a vertical profile over Dego. Cuneo–Levaldigi is 59 km to the west. Its midnight soundings were available on 27 of 30 January windows and 28 of 29 November windows. The episode data report the number of sampled levels below or at the 850 hPa surface (pressure at least 850 hPa) and the difference between the 925 hPa and reported surface temperatures when both are available. They provide regional context for the incoming air mass. [NOAA IGRA station archive](https://www.ncei.noaa.gov/pub/data/igra/data/data-por/ITM00016113-data.txt.zip) · [IGRA data format](https://www.ncei.noaa.gov/pub/data/igra/data/igra2-data-format.txt)

In the 140 fully observed late-January assessment hours, Montenotte was warmer than Ferrania during 40 of the 64 calm hours at Dego and 22 of its 76 other hours. In the corresponding November subset the upper station was warmer for 48 of 140 hours despite zero observed Dego calms. This limits the value of the two-site contrast as a stand-alone calm detector. The joint-NW response had all ten hours in range on the November nights starting on the 8th, 9th and 24th. Only the last of these falls in the assessment partition.

The same 59 calendar windows have a separate [hourly weather context](data/episode-meteorology.json) for Dego, Ferrania, Valzemola and Monte Settepani. Eight exports supply 16,689 accepted station-variable-hours. The 767 station-variable/night entries retain coverage; aggregates require all ten hours. These measurements describe precipitation, relative humidity, station pressure and incoming shortwave radiation where available. Incoming solar radiation at night cannot establish net longwave cooling or the surface sensible heat flux. On the January night starting on the 17th, gauges reported 0.4 mm at Dego and 0.8 mm at Ferrania, while all four gauges recorded zero on the 19th. The Montenotte–Ferrania temperature difference averaged −1.44 and −1.98 °C respectively. At Cuneo the 925 hPa minus surface temperature difference was +1.4 and −3.3 °C. These measurements do not establish clear-sky radiative cooling over Dego in the first case.

For a stratified, time-dependent pilot, the crucial missing constraints are the local low-level profile of temperature and wind, the lower thermal boundary through the night, and the exposure and height of the Dego anemometer. The historical hourly Mazzucca series was unavailable for the January events. A separate station and complete calm and ventilated episodes should remain available for independent assessment. Evaluate speed bias and MAE, calms detected and missed, false alarms, supported hours and angular error for measurable directions. The current [pass-driven and joint-NW response libraries](../../README.md) support conditional, scaled neutral reconstructions. An hour outside their published input ranges has no such prediction.

## Reproduce the audit

Run the following commands **from this directory** using Python 3.10+ and the project dependencies (NumPy, Matplotlib, certifi). The figure uses Latin Modern OTF fonts and `kpsewhich` from TeX Live. Use storage outside the checkout for provider files. Original regional exports stay in that cache. The [data notices](../../../../../DATA-LICENCES.md) identify providers and terms.

```sh
export BORMIDA_HISTORY_CACHE="$HOME/.cache/val-bormida/omirl_hourly_wind"
AUDIT_CACHE="$HOME/.cache/val-bormida/low-wind"
python3 ../../../../acquire.py --from-year 2021 --to-year 2025
python3 ../../../../extra_sources.py
python3 ../Station_Transfer/capture.py "$BORMIDA_HISTORY_CACHE"
python3 scripts/neighbors.py "$BORMIDA_HISTORY_CACHE" "$AUDIT_CACHE/low_wind_neighbors" --acquire
python3 scripts/maxima.py "$AUDIT_CACHE/wind_hourly_maxima" "$BORMIDA_HISTORY_CACHE" --fetch
python3 scripts/temperature_sources.py "$AUDIT_CACHE/omirl_hourly_temperature"
python3 scripts/soundings.py "$AUDIT_CACHE/radiosonde"
python3 scripts/ferrere.py "$AUDIT_CACHE/limet_ferrere" "$BORMIDA_HISTORY_CACHE" --acquire
python3 scripts/regional_wind.py "$BORMIDA_HISTORY_CACHE" "$AUDIT_CACHE/low_wind_neighbors" "$AUDIT_CACHE/extended_wind" --acquire
curl --fail --location https://www.arpa.piemonte.it/rischi_naturali/data/tr/velv/velv.geojson --output "$AUDIT_CACHE/velv"
python3 scripts/piemonte_daily.py "$AUDIT_CACHE/velv" "$AUDIT_CACHE/piemonte_daily" "$AUDIT_CACHE/low_wind_neighbors" --acquire
```

After the first run of `scripts/nights.py`, use `python3 scripts/episode_meteorology.py "$AUDIT_CACHE/episode_meteorology" "$AUDIT_CACHE/registries" data/nights.json data/episode-meteorology.json --acquire` to retrieve the eight dated regional exports and five station registers.

With the completed cache, the following commands work offline. The Mazzucca and Piemonte real-time snapshots are already frozen in [the project data directory](../../../../../data/) because those public endpoints roll forward. The night reader verifies their digests against the published manifest and the original solver-input hashes. If a provider revises archived data, preserve the original capture and record the changed digest before comparing versions.

```sh
python3 scripts/raw_audit.py "$BORMIDA_HISTORY_CACHE"
python3 scripts/matched_weather.py "$BORMIDA_HISTORY_CACHE" "$AUDIT_CACHE/low_wind_neighbors"
python3 scripts/neighbors.py "$BORMIDA_HISTORY_CACHE" "$AUDIT_CACHE/low_wind_neighbors"
python3 scripts/maxima.py "$AUDIT_CACHE/wind_hourly_maxima" "$BORMIDA_HISTORY_CACHE"
python3 scripts/regional_wind.py "$BORMIDA_HISTORY_CACHE" "$AUDIT_CACHE/low_wind_neighbors" "$AUDIT_CACHE/extended_wind"
python3 scripts/piemonte_daily.py "$AUDIT_CACHE/velv" "$AUDIT_CACHE/piemonte_daily" "$AUDIT_CACHE/low_wind_neighbors"
python3 scripts/ferrere.py "$AUDIT_CACHE/limet_ferrere" "$BORMIDA_HISTORY_CACHE"
python3 scripts/nights.py "$BORMIDA_HISTORY_CACHE" "$AUDIT_CACHE"
python3 scripts/episode_meteorology.py "$AUDIT_CACHE/episode_meteorology" "$AUDIT_CACHE/registries" data/nights.json data/episode-meteorology.json
python3 scripts/simultaneous.py "$BORMIDA_HISTORY_CACHE"
python3 scripts/figure.py
python3 scripts/verify.py
```

Use `shasum -a 256 -c data/SHA256SUMS` to compare with the exact distributed JSON and PNG bytes; render hashes may depend on Matplotlib, fonts and FreeType. `scripts/verify.py` checks the scientific accounting without requiring matching image bytes.

The [Ferrere browser response](data/ferrere-chart.json) records the station page, exact dated chart query, HTTP status and returned array. To repeat that check in the browser, open device 230, select the 30-day chart and inspect the request for the November 4–December 4 range. A different displayed period is a different observation. Feed this small record to `scripts/ferrere.py --chart` if it differs from the frozen one. Exact offline replay of Ferrere minute/daily counts requires the Cumulus responses with the digests in [the saved results](data/ferrere.json); the provider can replace the source. Their raw time series are not redistributed. The same source-revision caveat applies to the live VELV station inventory.
