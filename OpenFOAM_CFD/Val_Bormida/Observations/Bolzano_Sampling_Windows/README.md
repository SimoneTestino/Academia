# Matching model outputs to Bolzano sampling windows

Match a pre-collocated prediction to a published ground sampling interval using that interval’s spatial support, time zone, duration, species, quantity, unit and vertical support. Time integration uses duration-weighted intervals. Missing or incompatible predictions have a reason code. Observations below the analytical limit contribute no numeric residual. This module can also run without predictions to check the observational baseline.

Use the tab-delimited and original archives from the [PANGAEA dataset collection](https://doi.org/10.1594/PANGAEA.898761). Falocchi et al. provide the [tracer measurements, CC BY-NC 4.0](https://doi.org/10.1594/PANGAEA.898757). The CSV of generated keys and supported observation windows follows the source terms. Python 3.11+ and the standard library suffice for the matching code.

```sh
python support.py /path/to/archives/series.zip --output /path/to/processed_data/pairing.json --window-keys /path/to/processed_data/windows.csv
python verify.py /path/to/archives /path/to/thermal-cases /path/to/replay-results/paired-windows.csv /path/to/processed_data/window-check.json
```

The independent verifier uses the native cases produced by the [thermal-column benchmark](../Bolzano_Thermal_Column/) and the pairs produced by the [rank replay](../Bolzano_Replay/). It tests temporal integration, unit conversion, withheld and censored observations, incomplete coverage and mismatched supports. To test a field with actual pre-collocated interval means, pass `--predictions file.csv` to `support.py`. Use the exact column contract in [support.py](support.py). Source increments, horizontal footprint scores and a temperature field are ineligible as total observed tracer mole fractions.

A previous quantified sample at the same site provides a persistence baseline wherever such a sample exists. Only three morning pairs and 36 afternoon pairs have two quantified values. This measures observational persistence during the historical campaign.
