# A thermal-column benchmark at Bolzano airport

Ten small OpenFOAM v2512 cases test the numerical solution of one-dimensional thermal diffusion, the influence of vertical and time resolution, and the difference between predicted and observed temperatures at 19 interior radiometer levels. Each campaign uses the measured initial profile and measured top and bottom temperatures. Persistence of the initial profile provides an independent comparator. This is a reduced thermal model with measured boundaries. It does not predict stack concentrations.

Download the [PANGAEA collection](https://doi.org/10.1594/PANGAEA.898761) as tab-delimited `series.zip`. [Radiometer observations](https://doi.org/10.1594/PANGAEA.898759) and [sampling windows](https://doi.org/10.1594/PANGAEA.898757) by Falocchi et al. are CC BY-NC 4.0. Generated cases, held-out observations and figures stay in a user-selected output directory under the applicable source terms. The source code uses the [project MIT licence](../../LICENCE-CODE).

Use OpenCFD v2512 with `blockMesh`, `checkMesh` and `laplacianFoam`, Python 3.11+ with NumPy and SciPy, and optionally Matplotlib. Use a fresh cases directory on each run.

```sh
export FOAM_BASHRC=/path/to/OpenFOAM-v2512/etc/bashrc
export BTEX_PYTHON=/path/to/venv/bin/python
./run.sh /path/to/series.zip /path/to/cases
"$BTEX_PYTHON" verify.py /path/to/series.zip /path/to/cases
python figure.py /path/to/cases /path/to/figures
```

The comparison file records the source digests and thermal errors for both periods, plus independent historical tracer persistence controls. The verifier checks the native temperature fields against a tridiagonal finite-volume solution and an analytical sine-wave decay. Absolute time follows the authors' local clock. Scientific context and instruments are described in [Falocchi et al. (2020)](https://doi.org/10.5194/essd-12-277-2020).
