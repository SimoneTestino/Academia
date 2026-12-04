# Bolzano tracer observations: a rank comparison

Can a single measured wind column recover the order of the concentrations observed during the two BTEX tracer campaigns on 14 February 2017? This replay integrates a normalised horizontal footprint over each actual sampling window. It compares ranks against distance alone. A second analysis gives every site equal total weight and omits one site at a time. Neither score estimates ground-level concentrations in the Bormida valley.

## Reproduce the comparison

Use Python 3.11 or later with NumPy, SciPy and pyproj (versions in the [project requirements](../../scripts/requirements.txt)). From the [PANGAEA collection](https://doi.org/10.1594/PANGAEA.898761), download the tab-delimited children as a ZIP named `series.zip` and the authors’ original files as `original.zip` in the same directory. The programs read both archives directly. Specify an output directory outside this checkout.

```sh
python replay.py /path/to/archives /path/to/results
python site_sensitivity.py /path/to/archives/series.zip /path/to/results
python verify.py /path/to/results
```

`observational-replay.json` contains archive digests, the comparison between source editions, the two reference scores and all 24 campaign/parameter combinations. `results.json` contains the site-weighted comparisons. `verification.json` checks 176 coefficients with a second implementation using integer replication and unweighted Spearman correlation. Keep the generated sample-level CSV under the terms of the source dataset.

To draw bilingual figures, install Matplotlib and the Latin Modern OpenType fonts from TeX Live, make `kpsewhich` available, and run `python figure.py /path/to/results` from this directory. The project’s plotting code is MIT-licensed. Reuse of measurements and associated figures follows the terms of each dataset.

## Interpreting the ranks

The morning and afternoon campaigns have 28 and 51 sampling windows respectively at 14 sites each. Fourteen morning results below the analytical limit of 30 pptv receive tied ranks. The sensitivity test excludes three afternoon values at ASP14 for which the source editions disagree. With equal weight per site, the footprint ranks correlate at 0.382 (morning) and 0.622 (afternoon), versus 0.050 and 0.210 for distance alone. The result depends on the weighting and the sites retained. With equal weight per window, omitting ASP11 after excluding the discrepant ASP14 values gives a difference of −0.0004.

The horizontal calculation shares a SODAR wind column across all sampling sites. Buoyancy, vertical transport, local terrain flow and possible morning carry-over into the afternoon fall outside this comparison. The observations describe two experiments on one day.

Falocchi et al. provide the [experiment and instrumentation](https://doi.org/10.5194/essd-12-277-2020), the [tracer sampling data, CC BY-NC 4.0](https://doi.org/10.1594/PANGAEA.898757), and [SODAR wind data, CC BY 4.0](https://doi.org/10.1594/PANGAEA.898758).

## Timestamp precision

The two editions share 79 site/device/time keys when both interval edges are compared to the minute. With the source seconds retained, 78 windows match exactly. One start differs by 21 seconds; three concentrations differ among the 78 exactly matched windows. The replay retains the tabular edition as its primary series. The exact_support field and the timing differences are separate from the historical minute-key fields. Run python -m unittest test_window_metadata here to check the metadata handling with synthetic records.
