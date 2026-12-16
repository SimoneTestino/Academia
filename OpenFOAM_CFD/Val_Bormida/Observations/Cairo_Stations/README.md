# Cairo air monitoring stations

Start with the [existing annual concentrations and health benchmarks](Annual_Context/) and the [paired November and December wind and pollutant observations](Wind_Pairing/). Both comparisons preserve the differences between data channels and time intervals.

The observed series and two independent checks support the annual comparison for Bragno (OPAS 1044), Mazzucca (1043) and Villa Sanguinetti (1187).

## Rebuild annual air-quality observations

The catalogue covers 2017–2025. Retrieve the two reports and regional ZIP listed in `annual-inputs.json` into a working directory using the exact file names and SHA-256 digests in that manifest. The dated `region-2025.json` contains a transcription of selected plotted values with their one-based PDF pages. It is an input you can check against the regional report. Then use Python 3.10+ and Poppler:

```sh
python annual.py /path/to/inputs /path/to/output
python check_annual.py /path/to/inputs /path/to/output
```

The check compares 310 provider rows across independent CSV and GeoPackage encodings; the merged result contains 189 annual means and 36 annual hourly or daily maxima. A station, substance, metric and year identify each entry. Conflicts for Villa Sanguinetti PM₂.₅ in 2022–2024 are retained with both values. Benzene in ambient air follows table A4 of the local report, where the unit is explicit. Missing observations stay missing. Keep annual maxima separate from means. The sources manifest links the issuing bodies and exact data revisions. The regional dataset is CC BY 4.0. The official reports remain distributed by their publishers.

## Does the transport grid include the station?

Run `python footprints.py` with PyProj from the project requirements. The script transforms the project's published WGS84 station coordinates into Monte Mario / Italy zone 1 and computes the shortest horizontal distance to each closed grid rectangle. The two inputs in `grids.json` are the original 2 × 2 km Regione Liguria terrain footprints shared by the four native passive-pulse runs for each area. Each includes the source WCS request and raster hash. The projected grid supplies a metre scale. The displayed tenth of a kilometre is appropriate to this comparison. All six station–grid pairs lie outside. These distances refer to grid edges. A source location, a receptor height or a pollutant concentration cannot be inferred from them.

## Comparing equal emitted masses on an urban driving cycle

Use one of the two identified ISPRA workbooks with Python 3.11 or later. The download URL is mutable.

```sh
curl -fL 'https://fetransp.isprambiente.it/RESTfullEasy/rest/download/downloadExcel?nomeFile=fe.xlsx' -o fe.xlsx
python road_mass.py fe.xlsx
```

The program verifies the input SHA-256 and reads the urban `g/km U` columns for the Italian diesel passenger-car fleet and, separately, medium diesel Euro 3 passenger cars. The 2022-labelled edition is reproduced in `road-factors.json`. The update captured on 16 December 2026 has undated factor headers and is stored in `road-factors-20261216.json`. Both files are in grams per vehicle-kilometre. For a mass in grams, divide by the matching factor for vehicle-kilometres. Divide again by a declared trip length for a count of trips. NOx and direct NO₂ are separate inventory indicators. The PM fractions overlap. An equal emitted mass from roads and an elevated source does not imply the same concentrations in street-level air. The workbook is distributed by ISPRA.

Station coordinates come from the [project station catalogue](../../data/processed_data/stations.json). The [regional monitoring report for 2025](https://www.regione.liguria.it/components/com_publiccompetitions/includes/download.php?id=78699%3Aqualita-aria-2025.pdf) and the [local air monitoring report](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/report-QA-2025-valbormida.pdf) document annual measurements separately. Road inventory methodology and downloads are available from [ISPRA](https://emissioni.sina.isprambiente.it/fattori-di-emissione-trasporto-stradale/).

## Bragno PM₁₀, 15–16 November 2026

Page 4 of each Savona daily bulletin marks the Bragno daily PM₁₀ indicator unavailable. The OPAS responses retain two different numerical observations for those dates. The public chart leaves a gap for those specific values and the archived evidence retains them. No cause is given in the bulletins. To check the PDF column, date and source hashes using Poppler, run `python3 verify_bragno_bulletins.py bragno-pm10-202611.json /path/to/bulletins --fetch-bulletins`. For an offline replay, omit the download flag. The optional `--opas-snapshot` argument verifies the complete original response. [15 November bulletin, p. 4](https://www.arpal.liguria.it/contenuti_statici/bollettini_aria/report_giornaliero_SV-2026-11-15.pdf#page=4) · [16 November bulletin, p. 4](https://www.arpal.liguria.it/contenuti_statici/bollettini_aria/report_giornaliero_SV-2026-11-16.pdf#page=4)

## Coverage at Carcare, Cengio, Saliceto and Altare

The [external-station inventory](external-stations.json) separates observations from station equipment lists. For Carcare–Via Nazionale and Cengio–Rio Parasacco, it counts usable November 2026 OPAS hours by channel, independently retains negative values and inventories daily and annual regional indicators. The source labels distinguish daily means from daily maxima of rolling eight-hour means. Two compact frozen OPAS extracts preserve the values and validation status used in the count. The [input manifest](../../data/manifest.json) identifies the original responses, dates, source URLs and transformations.

At **Saliceto–Moizo**, the air network reports 360 valid gravimetric PM₁₀ daily values in 2023, 364 in 2024 and 317 in 2025. Benzo(a)pyrene is determined monthly. Repeated entries attached to different filter dates can represent the same laboratory result. The inventory includes separate one-day January checks of hourly NO₂ and O₃; these do not establish completeness for the rest of the year. [ARPA Piemonte station record](https://webgis.arpa.piemonte.it/qualita_aria_webapp/dati_anagrafici/index.php?NUMCODICE=004201-800) · [ARPA Piemonte 2025 report, p. 116](https://www.arpa.piemonte.it/media/10087#page=116)

At **Altare**, the RICREA / Contratto di Fiume network documented the rainfall event of 21–22 September 2025. Its mapped rain field covers approximately 50 km² on a 100 m grid at one-minute intervals. Availability of a continuous numerical archive, gauge coordinates or co-located wind and pollutant measurements has yet to be established. The regional layer’s historical point named ALTARE cannot currently be identified as a RICREA sensor. [Altare river agreement](https://www.cdf-liguria.net/cdf-comune-di-altare-sv/) · [Project description, p. 18](https://interreg-marittimo.eu/documents/d/smart-twin-transition/it-marittimo-news-projects_1-pdf#page=18)

After running the annual catalogue reconstruction above, run the following command from this directory. The last argument enables acquisition of missing Piemonte ARIAweb extracts. For offline replay, omit it. Original Ligurian archive inputs must match the published digests.

```sh
python3 external_stations.py /path/to/inputs/rqa.zip /path/to/output/annual-measurements.csv /path/to/piemonte-air-cache --acquire
```

## Multiyear observations in Cairo, Carcare and Cengio

The [ARPAL/ISPRA Dataview archive](https://opas.isprambiente.it/str_dataview_download) returned 21 station–parameter series across five sites for 1 January 2021–30 November 2026 using the hourly GMT export. These files contain 555,883 finite nonnegative measurements and 9,154 negative ones. The [monthly coverage and medians](opas-2021-2026.json) count negative values, blank cells and absent hourly rows separately. Medians use only nonnegative observations in their original units. The export does not attach a validation flag to individual rows. A separate 2024 extraction agreed row by row for the 20 comparable channels (175,680 time-labelled rows). Pass the separately downloaded 2024 directory as `--overlap-2024-cache /path/to/2024-cache` to repeat this comparison.

The PM records with numerical values at Mazzucca, Bragno and Villa Sanguinetti occur exclusively at 00 GMT. At Cengio–Rio Parasacco they also occur at other hours. The integration period of each instrument must be established before comparing these observations with a model.

For acquisition use Node.js with `playwright-core` available and its matching WebKit browser installed, or download the station ZIPs using the anonymous Dataview interface. The Python check reads the ZIPs offline. Use a separate source cache for each extraction period.

```sh
node acquire_opas_archive.cjs 2021-01-01 2026-11-30 /path/to/opas-multiyear-cache
python3 opas_archive.py /path/to/opas-multiyear-cache 2021-01-01 2026-11-30 opas-2021-2026.json
```
