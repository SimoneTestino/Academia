# Bolzano surface wind: withholding an entire station

For each ten-minute interval on 14 February 2017, estimate the east and north wind components at one BTEX station from the other stations operating at the same time. Compare the nearest station with the inverse-distance-squared vector average of the nearest three. The target station supplies no inputs to either estimate.

Download the [PANGAEA collection of Falocchi et al.](https://doi.org/10.1594/PANGAEA.898761) as `series.zip` (tab-delimited child datasets) and `original.zip` (authors’ original files) to a common directory. Python 3.11+ and its standard library suffice. Choose an existing output directory.

```sh
python compare.py /path/to/archives /path/to/processed_data/comparison.json
python verify.py /path/to/archives /path/to/processed_data/comparison.json /path/to/processed_data/verification.json
```

There are 1,726 usable station–interval pairs across 12 stations and 144 ten-minute intervals. The pooled vector RMSE is 2.179 m/s with one neighbour and 2.041 m/s with three. At eight stations the three-neighbour estimate gives the lower site RMSE. The comparison JSON records coverage, archive member digests, aggregate and per-station scores. The verifier reconstructs vectors independently from the original author file and checks 28 aggregate and station scores. This test measures one day of surface wind interpolation.

The variable-specific metadata gives a nominal wind measurement height of 10 m above ground. Individual sensor heights require separate confirmation. The provider web table says UTC while the source DAT labels identical time stamps and wind measurements UTC+1. The pairing uses the common interval-end labels and delimits the day using the authors’ local clock. An external time series would require independent time-zone reconciliation. [Station dataset and attribution, CC BY 4.0](https://doi.org/10.1594/PANGAEA.898760) · [Falocchi et al., §3.1.1 and Table 1](https://doi.org/10.5194/essd-12-277-2020)
