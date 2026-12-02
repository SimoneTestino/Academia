# Historic atmospheric profiles, Bolzano Tracer Experiment

Python extracts the SODAR wind profiles and microwave radiometer temperatures on their original vertical levels, instrument coordinates and averaging intervals. The independent audit reads the archived instrument exports and checks the published tabular values. The workflow describes the observations available for a future three-dimensional model comparison. No 3D validation has been completed.

The experiment and instrument processing are documented in [Falocchi et al. (2020), §§3 and 5, Table 3](https://doi.org/10.5194/essd-12-277-2020). Consult the original [PANGAEA collection and terms for its individual datasets](https://doi.org/10.1594/PANGAEA.898761). Download the collection as a tab-delimited archive named `series.zip` and the authors’ original data archive as `original.zip` into a working directory. Primary data and its derived plots are not distributed here. The scripts use the Python standard library, with NumPy and Matplotlib for optional figures.

```sh
python extract.py /path/to/archives /path/to/output
python check.py /path/to/archives /path/to/output
python figures.py /path/to/output
```
