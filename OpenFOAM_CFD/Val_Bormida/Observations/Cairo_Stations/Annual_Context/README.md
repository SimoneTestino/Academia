# What the stations measured before the scenario

The primary result is a pattern across years. Both Bragno and Mazzucca recorded annual benzo[a]pyrene (BaP) in PM₁₀ above 1 ng/m³ in every year from 2019 to 2025. In 2017 Bragno equalled 1 and in 2018 Mazzucca measured 0.8. The comparison uses the annual target in the [ARPAL report, table A5, PDF p. 41](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/report-QA-2025-valbormida.pdf#page=41). It does not assign a source.

| 2025 annual mean | Bragno | Mazzucca | Villa Sanguinetti | WHO 2021 guideline | Italy 2030 general limit |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fine particles, PM₂.₅ (µg/m³) | 14 | 13 | 13 | 5 | 10 |
| PM₁₀ (µg/m³) | 21 | 19 | 20 | 15 | 20 |
| NO₂ (µg/m³) | 12 | 9 | 13 | 10 | 20 |
| BaP in PM₁₀ (ng/m³) | 2.4 | 1.4 | 0.8 | — | 1 |

The Bragno and Villa Sanguinetti PM₁₀ means differ by just 1 µg/m³. The ratio of their published BaP means is three. A particulate-mass instrument cannot replace chemical analysis. The difference is not a threefold estimate of health risk. For Bragno the [local narrative, PDF p. 10](https://www.provincia.savona.it/sites/default/files/allegati/ippc/documenti-autocontrolli/report-QA-2025-valbormida.pdf#page=10) says 2.5. We retain 2.4 from the local tables 6 and A5 (PDF pp. 26 and 41) and the [regional assessment, p. 76](https://www.regione.liguria.it/components/com_publiccompetitions/includes/download.php?id=78699%3Aqualita-aria-2025.pdf#page=76). They refer to the same monitoring series. Both readings exceed 1.

Read [WHO Table 0.1](https://www.ncbi.nlm.nih.gov/books/NBK574582/table/fm-ch1.tab1/) as health guidance. The dash means the table does not supply a BaP guideline. The separate [Italian decree](https://www.gazzettaufficiale.it/eli/id/2026/12/14/26G00247/sg) was published on 14 December 2026, enters into force on 29 December 2026 and lists the [2030 values in Annex I, Section 1, Table 1](https://www.gazzettaufficiale.it/eli/gu/2026/12/14/290/sg/pdf#page=23). These benchmarks do not determine compliance in 2025.

[WHO](https://www.who.int/news-room/fact-sheets/detail/ambient-(outdoor)-air-quality-and-health) documents cardiovascular and respiratory consequences of exposure to particulate matter. The [UKHSA review](https://www.gov.uk/government/publications/municipal-waste-incinerators-emissions-impact-on-health/epidemiological-evidence-review-in-the-uk-and-eu-following-implementation-of-the-waste-incineration-directive) and a [wider systematic review](https://pubmed.ncbi.nlm.nih.gov/40442661/) study different facilities, periods and outcomes. Neither supplies a local effect estimate. Assessing a future plant would require source-specific releases, tested transport, chemical transformation, exposure and a health assessment with an appropriate counterfactual.

## Reproduction

Run `python -B annual_context.py` from this folder to recalculate the comparisons from the [regional values](../region-2025.json) and the [dated BaP series](bap.json). Run `python -B verify_series.py REPORTS` with Poppler and the two files arpal25.pdf and region25.pdf in REPORTS to check source identities and reproduce the discrepancy. [Reference metadata](references.json) distinguish the dates and quantities. See the [complete annual series](../) for earlier monitoring sites and coverage.

## The same PM₁₀ mass can have different chemical composition

Bragno and Saliceto–Moizo both recorded 21 µg/m³ of PM₁₀ in 2025. Benzo[a]pyrene in the PM₁₀ fraction averaged 2.4 and 0.7 ng/m³ respectively. The stations have different settings and sampling coverage. These two annual indicators cannot identify an emitting source or determine individual risk.

For Saliceto–Moizo, see the Cuneo report by Arpa Piemonte, [table 9](https://www.arpa.piemonte.it/media/10087#page=25) and [table 17](https://www.arpa.piemonte.it/media/10087#page=57). The [coverage note](https://www.arpa.piemonte.it/media/10087#page=118) explains why NO₂ is excluded. Its 2025 cell in table 12 is blank. Run `python3 cross_border.py cuneo-2025.pdf` with Poppler installed to verify the report digest and compare both indicators with aggregation 711 from the [regional air service](../external-stations.json). The [derived record](saliceto.json) distinguishes the Moizo air station from the Bergalli wind instrument.
