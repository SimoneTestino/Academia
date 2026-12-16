# Annual emissions and road traffic

A single car count hides two decisions. Which chemical are we comparing, and how far does a car travel? This calculation converts reported **mass** for individual substances to vehicle-kilometres and then to a count of one-year travel budgets. It does not estimate ground-level concentration, toxicity, disease or exposure.

## Three published operating records

The entries below are annual masses from the stated incineration lines for 2023. The second number in each pair is the corresponding mileage of an average passenger car in Italy for one year, rounded to the nearest whole vehicle. Sizes, feedstocks, treatment technologies and operating hours differ. These totals do not establish which plant is more efficient.

| Plant and annual record | NOₓ, kg | Car-years for NOₓ | CO, kg | Car-years for CO |
| --- | ---: | ---: | ---: | ---: |
| [Modena, p. 11](https://www.arpae.it/it/il-territorio/modena/report-a-modena/rifiuti/inceneritore-di-via-cavazza-monitoraggio-ambientale-report-vari/sintesidatifunzionamentoecontrolloinceneritore2023#page=11) | 62,404 | 22,779 | 6,732 | 1,751 |
| [Parma, table 22, p. 42](https://gruppoiren.it/content/dam/iren/documents/it/i-nostri-servizi/ambiente/recupero-energia/termovalorizzatore-parma/DA%20PAI%20PR%202024.pdf#page=42) | 41,488.16 | 15,144 | 11,104.86 | 2,888 |
| [Torino, table 12, p. 26](https://www.trm.to.it/content/dam/trm/documents/chi-siamo/sistema-di-gestione/TRM_Dichiarazione%20ambientale%202025.pdf#page=26) | 188,160 | 68,684 | 31,190 | 8,111 |

For Modena in 2023, 62,404 kg of NOₓ correspond to 249.41 million vehicle-km. The CO result is 19.17 million vehicle-km. The same plant produces two answers differing by a factor of 13. Restricting the comparison to passenger diesels gives 11,374 and 11,812 annual travel budgets respectively. Do not add these counts. There is no single pollution equivalent.

## Calculation and boundaries

* Each annual mass in kg is multiplied by 1,000 to obtain grams. Divide by the [ISPRA total emission factor](https://fetransp.isprambiente.it/) for the same substance in grams per vehicle-km. Divide the resulting distance by [Istat 2023 mean distance, tables 3 and 6](https://www.istat.it/wp-content/uploads/2026/09/FOCUS-Percorrenze-veicoli-2023.pdf#page=8). This gives 10,949 km for all M1 passenger cars excluding motor caravans and 13,383 km for passenger diesels. The current workbook labels its columns by unit and driving cycle without specifying the fleet year. Its fingerprint identifies this 16 December 2026 capture. The archived 2022 factors give a separate sensitivity.
* Use the combined cycle for annual mileage. Compare the [urban factors](../../Cairo_Stations/road-factors-20261216.json) only on an explicitly urban trip. Use aggregate NOₓ expressed as NO₂ mass throughout. The [stack convention](https://eur-lex.europa.eu/eli/dir/2010/75/oj?locale=it) is in Annex VI, Part 3, §1.1. The ambient NO₂ concentration is a different quantity. Emissions from a stack and tailpipes have different heights, chemistry and dilution.
* The [ARLIR notice, p. 6](https://www.arlir.liguria.it/images/AMMtrasp/avvisi/avviso_15_4_26.pdf#page=6) specifies a minimum treatment capacity. For a conditional calculation only, assume 220,000 tonnes actually treated in one year. Multiply each of ten annual ratios of mass to tonnage recorded at Modena in 2014–23 by that same assumed quantity. The median result is 69.19 tonnes of NOₓ (range 63.24–86.74) and 8.84 tonnes of CO (6.72–9.97). The operating years for a single plant are correlated. The span is neither a confidence interval nor a prediction for Liguria. We also retain the three Torino intensities using waste incinerated rather than total deliveries. The operating comparisons use declared masses and do not assume perpetual operation at an emission limit.

## Throughput sensitivity

The [market consultation summarised on page 3 of the ARLIR notice](https://www.arlir.liguria.it/images/AMMtrasp/avvisi/avviso_15_4_26.pdf#page=3) reports 268,000–350,000 tonnes per year and optional reductions or extensions to 200,000 or 400,000. The minimum in the later notice is 220,000. Neither document establishes realised throughput or stack emissions. For each of these three examples we assume the stated tonnage is actually processed. The kg per tonne for NOₓ and CO are held at their respective 2014–23 Modena medians. These medians need not refer to the same calendar year.

| Assumed tonnes processed per year | NOₓ, tonnes | Car-years for NOₓ | CO, tonnes | Car-years for CO |
|---:|---:|---:|---:|---:|
| 220,000 | 69.19 | 25,256 | 8.84 | 2,299 |
| 268,000 | 84.28 | 30,766 | 10.77 | 2,800 |
| 350,000 | 110.07 | 40,180 | 14.06 | 3,657 |

The [calculation file](data/comparison.json) also reports the separate diesel comparison and the low and high annual factors. All rows describe stack emission mass. To compare breathing-zone concentrations, the road and stack would each require a transport and chemistry calculation.

## Reproduce

Run from this directory. The [versioned input values](data/inputs.json) and [source ledger](data/sources.json) contain the units, cell addresses, page numbers and checksums. The calculations need only Python 3.11 or later.

```sh
python -B scripts/compare.py
python -B scripts/check.py
```

With Poppler and openpyxl, verify the source extraction using `python -B scripts/extract_sources.py DIR`. Put the cited files in DIR under the names modena-2022.pdf, modena-2023.pdf, parma-2023.pdf, torino-2024.pdf, istat-km-2023.pdf, arlir-wte-avviso.pdf and isprafleet.xlsx. Use `--previous FILE` for the older ISPRA workbook. The same URL can serve a different edition. A changed digest fails closed. All conversions can be recomputed without the provider workbooks from the frozen numeric inputs. [Full results](data/comparison.json) include the alternative mileage and factor conventions.
