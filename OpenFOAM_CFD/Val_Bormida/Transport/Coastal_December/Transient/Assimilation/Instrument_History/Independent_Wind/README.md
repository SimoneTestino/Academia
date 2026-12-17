# Which station follows the wind at La Filippa?

A pass can resemble a valley on average while missing the changes that distinguish one day from another. The distinction matters when selecting inputs for a dispersion model.

In the 60 comparable daytime windows in complete month pairs, **Cadibona had the smallest average difference** from the wind axes tabulated at La Filippa. **Dego tracked more of the variation tied to the date.** Replacing Dego with its record in the same month of the other year increased the average difference by 4.03°. Cadibona changed by only 0.56°.

| Ligurian station | Same date | Other days in the campaign | Equivalent date rank in the other year | Months favouring the actual year |
| --- | ---: | ---: | ---: | ---: |
| Dego–Girini | 26.68° | 29.97° | 30.72° | 9/10 |
| Cadibona | 21.44° | 23.23° | 22.00° | 5/10 |
| Savona | 28.48° | 27.74° | 28.44° | 5/10 |

Distances compare two frequency distributions. A steady northerly and a steady southerly have **zero** distance here. Retaining only the axis prevents a change of wind convention from mimicking a reversal. It also makes this comparison unsuitable for deciding which way a plume travelled.

## Reading the reports

The [Province of Savona](https://www.provincia.savona.it/impianti/impianto-autorizzato-aia/discarica-filippa) hosts annual documents for La Filippa in Cairo Montenotte. The wind tables appear in the odour appendices of [2021, PDF pp. 49–84](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/Relazione%20annuale%202021La%20Filippa.pdf#page=49) and [2022, PDF pp. 53–88](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/report-2022-lafilippa.pdf#page=53). We use only the frequency tables. The heading gives 44.409167° N, 8.252778° E. This locates the calculation, with insufficient information to establish the mast position and exposure. The description of the weather records in the [2025 report, section 6.4](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/La%20Filippa%20SpA_Relazione%20Annuale_2025.pdf#page=26) does not supply an hourly series for these dates.

Each month contributes three windows, 07:00–15:00 Italian standard time. The primary match uses eight hours starting at 06:00 UTC. We check the printed dates rather than trusting page order. In September 2022 page 78 contains 7 September and page 79 contains 6 September. Two readers independently extracted 9,519 numeric cells, including the available margins. Margins were absent on three pages. We retain the printed precision and normalise each window separately.

No table assigns frequency to the lowest speed class, variable wind or calm. The way those classes were populated is unknown. All 72 windows are in daylight. **These documents cannot establish whether a calm occurred overnight.** The header gives thresholds without units. Interpreting 2.3 as m/s is a separate sensitivity calculation. Its strict and inclusive bounds have no effect on the angular test.

## Comparisons

The [analysis plan](DESIGN.md) specifies eligibility and controls. Half-open bins start at 0°, with 360° returned to 0°. We fold the 16 sectors onto eight axes. On that circle, each edge spans 22.5°. If `s` is the cumulative difference between normalised histograms, the least cost of moving one distribution to the other is `22.5 × sum(abs(s − median(s)))` degrees. The free circulating flow is removed by subtracting the median. Independent minimum-cost assignments on 100 synthetic pairs check the formula.

* Of 72 windows, 69 have complete speeds and at least four eligible bearings at all three comparison stations. Mean distances are 25.70°, 20.79° and 27.47° in table order.
* On the 63 windows shared by both controls, using the other year increases those means by 4.49°, 0.35° and 0.61°. Omitting one calendar month at a time leaves Dego's advantage between 4.07° and 5.30°. Under alternative clocks and a lower speed cutoff Dego retains an advantage of over 4°.
* The table above is a stricter, supplementary check. It includes every day in both years for ten months, omitting February and September. Exchanging the years jointly for each calendar month yields 1,024 possible assignments. Nine give Dego an advantage at least as large as observed. This count describes sensitivity to the date labels. Calendar years may differ systematically, and these selected campaigns cannot represent annual conditions.

All 19 stations are retained in the [matched results](data/matching.json), with the original three highlighted in advance. The [independent extraction and paired-month check](data/audit.json) and [source fingerprints](data/inventory.json) accompany them. No 2026 wind or concentration prediction was used or validated.

## Reproduce

Use Python 3.11 or later with NumPy, SciPy, pyproj, PyMuPDF and Poppler's `pdftotext`. First build the hourly `$CACHE/pairs` archives using the [parent instructions](../README.md). Run from this directory. The first command works without network access. The second downloads the five source reports if absent. Subsequent commands compare results with the committed files.

```sh
python3 -B scripts/test_axes.py
python3 -B scripts/appendices.py "$CACHE/filippa" --fetch
python3 -B scripts/matching.py "$CACHE/filippa" "$CACHE/pairs"
python3 -B scripts/cross_read.py "$CACHE/filippa"
```
