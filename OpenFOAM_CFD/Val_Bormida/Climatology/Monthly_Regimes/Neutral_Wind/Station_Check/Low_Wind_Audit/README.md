# Low winds at Dego–Girini

The [extended station comparison](../../../../../Transport/Coastal_December/Transient/Assimilation/Instrument_History/) checks 19 wind records through November 2026. Its calendar extends the January–October comparison below by one month.

This audit asks whether the sharp reduction in reported low winds is visible in the original observations, whether other stations changed at the same time and which overnight conditions the archived neutral model reproduces. A calm hour means an accepted hourly mean wind **strictly below 0.5 m/s** at Dego. Speed counts include observations without a usable direction.

![Observed monthly calm frequencies and exact low-speed bins](assets/dego-wind-record-en.png)

[Figura in italiano](assets/dego-wind-record-it.png) · [Station checks and earlier model validation](../README.md) · [Project map](../../../../../.system/ai/CICERONE.md)

### Reproduce the handbook figures and tables

From this directory, Python 3 can render the four components in either language using the local data, without additional packages or a network connection. The HTML embeds the plots, styles and KaTeX font.

```sh
python3 scripts/render_wind_figures.py --lang en --output /tmp/wind-evaluation-en.html
python3 scripts/render_wind_figures.py --lang it --output /tmp/wind-evaluation-it.html
```

The monthly frequencies use [paired station coverage](data/neighbors.json) and the [Dego audit](data/raw-audit.json). Months below 75% coverage are left as gaps. The same Dego audit supplies the distribution of low-speed readings. For the current valley-floor model, the second figure averages the paired Dego speeds for each covered December day. The evaluation table uses the [49 matched hours](data/december-verification.json) and each comparator’s wind for the same hours. The direct-field table shows [two native runs with Mazzucca inflow](data/december-native-comparison.json). Use `--edition r57` to reproduce the archived Bergalli figure and tables from the previous handbook.

To verify the four full bilingual components against a saved HTML edition of the handbook, run `python3 scripts/render_wind_figures.py --check-handbook /path/to/handbook.html`. The command checks each component byte for byte and prints its SHA-256 digest. The [chart geometry and table calculations](scripts/wind_quality_figures.py) are shared with the handbook producer.

[Direct OpenFOAM tests of terrain smoothing and station forcing](NATIVE_WIND.md) give the native fields, paired errors, calm counts and solver diagnostics.

[December spatial wind analysis](DECEMBER_SPATIAL.md) compares the regional direction contrast with the frozen valley-floor CFD and Mazzucca observations on identical hours. The speed and direction conclusions are evaluated separately.

[A fixed direction rule on November and December hours](DIRECTIONAL_OVERLAY.md) retains the current response speed and evaluates the regional direction separately, including calm and episode checks.

### Reproduce the two native December wind fields

The handbook viewer reads the [sampled streamlines](data/december-native-streamlines.json) from the Mazzucca-driven OpenFOAM solutions at 08:00 UTC on 5 December and 11:00 UTC on 8 December 2026. Each compact field records the SHA-256 digest of its original cell velocity file. Individual station observations apply at their own location and are stored separately from map-display markers at model-ground elevation.

After reproducing the [native runs](NATIVE_WIND.md), the following command checks the velocity file digests and repeats the streamline integration. `EXPERIMENT_RUNS` must contain the two solved directories `5-mazzucca` and `8-mazzucca`. The same 44 Halton seeds cover the 30 km model domain in both cases. RK2 integrates forwards and backwards in the steady three-dimensional field and stops at the documented domain limits. Each vertex stores position rounded to metres and three-dimensional speed rounded to 0.001 m/s.

```sh
"$WIND_PYTHON" scripts/december_streamlines.py "$EXPERIMENT_RUNS" data/december-native-comparison.json ../../../../../scripts ../.. /tmp/december-native-streamlines.json
cmp data/december-native-streamlines.json /tmp/december-native-streamlines.json
```

## Observational change

The [native station scorecard](data/wind-skill.json) compares speed, bias, measurable direction and calms on the original 36 Dego cases and all five cases coinciding with the 2024 Bergalli series. The [December time holdout](data/december-verification.json) tests previously frozen responses on 5–10 December 2026. Directions are compared by their shortest circular distance. The project speed target is a normalized mean absolute error of at most 20%, computed as the sum of absolute errors divided by the sum of observations. Evaluate each station and weather regime separately; also inspect the denominators and absolute errors. Dego uses hourly means, Bergalli instantaneous readings at the end of the hour. [Meteorological performance evaluation, §3](https://www.epa.gov/sites/production/files/2020-10/documents/wrf_mpe_12km_conus_2014_final_0.pdf#page=12)

The original fields give a normalized error of 168.4% at Dego and 582.5% at Bergalli. In the new six-day period, 144 hourly Dego and Cadibona speeds were available. On the 49 hours with both input directions supported, assuming the OPAS timestamp denotes the beginning of a CET hour, the frozen valley-driven field response gives 15.7% (0.429 m/s MAE), compared with 17.4% (0.476 m/s) using Mazzucca alone. The direction errors are 40.4° and 39.3°. No Dego calms occurred. On the other two clock alignments the valley-driven speed errors are 25.4% and 20.1%, each with 49 eligible hours; the JSON also reports the 31 identical hours across all alignments. These are simultaneous station reconstructions from prior CFD fields. The aggregate for the 49 hours characterizes the two supported Mazzucca sectors during this period.

An explicit clock check matches NO₂ in Mazzucca's OPAS rows against the EEA hourly E2a intervals at the same station. Across the same 157 EEA intervals, all 157 OPAS readings matched within 0.01 µg/m³ at the EEA interval start (UTC+1). The preceding and following OPAS labels gave zero and one match respectively. This supports the primary CET/start convention for the shared row label. The wind instrument's own averaging window remains undocumented. The [paired readings](data/mazzucca-clock.json) record the source hashes, every comparison and its unit. To regenerate from the captured OPAS JSON, its sibling `.receipt.json` and the EEA Parquet file, use Python with DuckDB and run `python3 scripts/mazzucca_clock.py "$OPAS_JSON" "$EEA_PARQUET" /tmp/mazzucca-clock.json`. [EEA interval conventions](https://eeadmz1-downloads-webapp.azurewebsites.net/)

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

## Bergalli and Dego on the same 2024 hours

An annual extract from the hourly meteorological request service adds an observation on the Piemonte side of the valley. The legend supplied with the CSVs (pp. 1–2, digest in the results) defines Bergalli speed, direction and air temperature as **point readings at the expiry of a UTC hour**. We paired each reading there with the Ligurian mean over the hour ending at that instant. The two sites contribute the same intervals to each semester. A Bergalli speed below 0.5 m/s represents a subthreshold reading at that instant; it does not establish a full hour of calm. [Method, checks, coverage and complete tables](data/bergalli-2024.json)

| 2024 common intervals, regular speed flags only | Shared hours | Dego hourly means <0.5 m/s | Bergalli end-of-hour samples <0.5 m/s | Both below threshold |
| --- | ---: | ---: | ---: | ---: |
| January–June | 4,235 | 926 (21.87%) | 1,263 (29.82%) | 483 |
| July–December | 4,287 | 82 (1.91%) | 1,800 (41.99%) | 52 |

Bergalli supplied 8,558 regular, finite speeds out of 8,784 requested hours. Its remaining records contained 218 uncertain speeds, all below 0.5 m/s, and eight missing values. If uncertain speeds are retained as a sensitivity check, the two shared samples become 4,327 and 4,410 hours, with 1,355 and 1,923 subthreshold Bergalli readings respectively. The two sites changed in opposite directions between these semesters. Different seasons, site exposure and temporal support limit any causal interpretation. Both clock alignments and each month are available in the linked table.

A second intersection adds **Cadibona, Stella–Burdone and Monte Settepani** to Dego and Bergalli. These are five wind stations with overlapping 2024 records. They differ from the November 2026 network that includes Mazzucca and tests availability at Ferrere. The five stations share 2,144 and 4,200 hours in the two 2024 semesters. Only 95 April hours and zero May and June hours survive the larger intersection. Ten January nights have all ten required hours at all five stations, including four in Dego’s sustained-calm category. On the night starting on 17 January, Bergalli averaged 0.45 m/s over ten regular endpoint readings, six below 0.5 m/s. On the night starting on 19 January, nine regular readings averaged 2.29 m/s and none was below the threshold. Neither result evaluates a 2024 three-dimensional prediction at Bergalli.

**Dati forniti dall’Agenzia Regionale per la Protezione Ambientale del Piemonte.** Source: Arpa Piemonte. SKEE / Simone Testino matched times, classified observations and calculated the statistics above. Historical request-service CSVs and correspondence are held outside the publication. For a fresh extract, request the annual 2024 CSVs for station 004201900 (Saliceto–Bergalli), wind speed, wind direction and temperature. Save the three files and associated `legenda_hh.pdf` in a dedicated directory. A new export may have different bytes because its request number and processing time are included; the published digests identify the version analysed here. [Hourly request service](https://webgis.arpa.piemonte.it/radar/open-scripts/richiesta_dati_hh.php) · [ARPA Piemonte attribution conditions](https://www.arpa.piemonte.it/scheda-informativa/richieste-dati)

```sh
python3 scripts/bergalli_2024.py /path/to/bergalli-2024 "$BORMIDA_HISTORY_CACHE" "$AUDIT_CACHE/low_wind_neighbors"
```

### Original neutral OpenFOAM fields at Bergalli

Five of the 36 original fields have 2024 forcing intervals covered by the Bergalli archive. Cadibona supplied the boundary wind. The Bergalli station was independent of forcing and case selection, which followed wind regimes at Dego. At the nearest first-layer cell the model exceeded **all five** regular Bergalli end-of-hour speeds, with a mean error of **+3.029 m/s**. Using Cadibona itself gave +3.600 m/s. Three Bergalli endpoints were 0.0 m/s, while the model returned 6.977, 2.226 and 2.622 m/s. Taking the left endpoint instead gave four overestimates and a mean error of +2.509 m/s. Different temporal support and the small, selected sample limit extrapolation to other hours. [Case data, sensitivities and hashes of the native fields](data/bergalli-native-fields.json)

**Coordinate correction.** The hourly CSV headers label their coordinates UTM without specifying the datum. The first release of this check treated them as WGS84. The ARPA wind inventory explicitly gives E 434874 m, N 4917381 m in WGS84 UTM zone 32N, 214.7 m from that earlier interpretation. Its geographic point at 8.18222° E, 44.40667° N projects 17.1 m from the explicit UTM position. Both inventory representations select the same nearest cell and give five overestimates. Using the primary projected position, the cell centre is 180.4 m away horizontally. Bilinear interpolation of both horizontal components on the same first layer gives a mean error of +3.122 m/s. [Official ARPA anemometer inventory](https://www.arpa.piemonte.it/rischi_naturali/data/tr/velv/velv.geojson) · [Station and instrument record](https://utility.arpa.piemonte.it/meteoidro/stazione_meteorologica/PIE-004201-900-1990-02-14/)

#### How the model raises the valley floor at Bergalli

| Elevation at the official UTM position | Metres |
| --- | ---: |
| Station ground reported by ARPA Piemonte | 385.0 |
| Regional 5 m LiDAR DTM, bilinear | 387.0 |
| Terrain raster supplied to the solver at 100 m spacing, bilinear | 387.9 |
| The same raster after the solver's Gaussian terrain filter (250 m standard deviation) | 421.2 |
| Ground interpolated from the four 500 m mesh vertices | 431.2 |
| Surface interpolated through the centres of first-layer wind cells | 452.2 |

The high-resolution DTM and the 100 m source place the valley floor within 3 m of the station's reported ground. The terrain filter raises the elevation at this point by 33.3 m. Reconstructing the surface from the 500 m vertices adds another 9.9 m. The four ground vertices are noncoplanar. The two possible diagonal triangulations give 428.9 and 438.0 m at the point, compared with 431.2 m by bilinear interpolation. All the source pixels influencing the filtered station value are present. The nominal sensor elevation is 395 m, including its 10 m support. The surface interpolated through the first-layer wind cell centres is 57.2 m above this nominal height. Ground vertices and wind cell centres describe distinct surfaces over a varying slope. The GeoTIFFs have a horizontal CRS only and the station elevation is reported above sea level; a common surveyed vertical reference remains unverified. These diagnostics identify how the grid represents the valley floor at this site. Quantifying the effect on wind speed requires a separate wind solution. [Raster checks, smoothing and alternate site coordinates](data/bergalli-terrain.json) · [Regional LiDAR DTM, licence CC BY 4.0](https://www.geoportale.piemonte.it/geonetwork/auth/api/records/r_piemon:224de2ac-023e-441c-9ae0-ea493b217a8e)

To repeat the spatial check, supply a cached copy of the official wind inventory and the three annual CSVs, use the [native case workflow](../../README.md), and download the exact regional 5 m WCS tile identified by `fine_raster_request` in the terrain results. The 100 m raster and 500 m vertices are in this repository. Commands are relative to this directory.

```sh
python3 scripts/bergalli_native_fields.py ../../runs ../../assets/index.json /path/to/bergalli-2024 /path/to/velv /tmp/bergalli-native-fields.json
python3 scripts/bergalli_terrain.py /path/to/velv /path/to/regional-5m.tif ../../../../../data/processed_data/overview_100m.tif ../../assets/terrain.json /tmp/bergalli-native-fields.json /tmp/bergalli-terrain.json
```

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

### Historical wind availability at Mazzucca

The public regional air dashboard for Cairo Montenotte, Località Mazzucca, listed six parameters under 2024: benzene, benzo(a)pyrene, NO₂, PM₁₀, PM₂.₅ and SO₂. Wind speed and direction are absent from this selection. The site has a documented anemometer and a separate rolling OPAS wind feed. Those facts establish neither the public availability nor the absence of an underlying historical wind record at ARPAL. To repeat the dated observation with Node.js, Playwright Core and WebKit, run `node scripts/mazzucca_archive_check.cjs /path/to/mazzucca-wind-access.json`. [Dated selector result, provider guide and instrument source](data/mazzucca-wind-access.json)

## Reproduce the audit

From this directory the native scorecard runs with Python 3. The December test also requires NumPy. Acquire the two December extracts using the existing regional adapter and replay with the frozen OPAS wind snapshot. The snapshot contains only the required fields, with the original response hash in the header. Attribution: ARPAL / OPAS–ISPRA, IODL 2.0. Dati forniti dall’Agenzia Regionale per la Protezione Ambientale del Piemonte.

```sh
python3 scripts/wind_skill.py ../../assets/index.json data/bergalli-native-fields.json /tmp/wind-skill.json
python3 -m unittest discover -s scripts -p test_wind_skill.py
mkdir -p /tmp/bormida-december-observations
PYTHONPATH=../../../.. python3 - <<'PY'
import json
from pathlib import Path
from acquire import STATIONS, extract

cache = Path("/tmp/bormida-december-observations")
for code, name in STATIONS.items():
    data, receipt = extract(code, name, 2026, "05/12", "10/12")
    (cache / (code + ".csv")).write_bytes(data)
    (cache / (code + ".json")).write_text(json.dumps(receipt))
PY
python3 scripts/december_verification.py /tmp/bormida-december-observations data/december-mazzucca-wind.json ../November_Vectors/model_catalog.json ../Station_Transfer/parameters.json /tmp/december-verification.json
```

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

[Wind transfer across Dego and Bergalli in 2024](CHANNELING.md) compares terrain channeling, neutral OpenFOAM response and the other valley station on common hours.

[Archived Météo-France AROME 10 m wind](AROME.md) compares atmospheric forecasts with the stations, persistence and neutral CFD on matched 2024 hours.
