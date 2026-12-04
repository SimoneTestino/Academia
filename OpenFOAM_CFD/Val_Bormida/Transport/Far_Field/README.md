# An inert continuous tracer over 50 km of flat ground

This verification case solves the steady parabolic advection–diffusion equation. The constant wind is 4 m/s and transverse diffusivity is 10 m²/s in both directions. The normalised scalar S = UC/Q has units m⁻². Its integral over any cross-section is one. Initial lateral and vertical standard deviations are 60 and 20 m, and the prescribed centre height is 120 m. The mirrored Gaussian initial data and all the profiles used for checking are integrated over native cells. The effective centre height is a test parameter. No mass emission rate, stack diameter or operating capacity is assigned to an installation.

OpenCFD OpenFOAM v2512 laplacianFoam advances transverse diffusion on a 5.6 km wide, 2.4 km high section with reflecting boundaries. A uniform longitudinal velocity maps solver time to distance in the stationary problem. The simulation includes the equivalent of 50 km of downwind transport, represented by 51 saved planes and finer integration steps. It omits longitudinal diffusion, vertical wind shear, stratification, physical plume rise, chemistry and deposition. This verification alone provides no geographical dispersion result. The analytical reference uses reflected images at the finite outer boundaries as well as at the ground. [Gaussian plume in a neutral atmosphere, equation 1](https://amt.copernicus.org/articles/15/3611/2022/).

| Grid | Crosswind × vertical | Equivalent longitudinal step | Cells per transverse plane | Maximum normalised integrated absolute error |
| --- | --- | --- | --- | --- |
| Coarse | 40 × 20 m | 100 m | 16,800 | 1.6414% |
| Medium | 20 × 10 m | 50 m | 67,200 | 0.4192% |
| Fine | 10 × 5 m | 25 m | 268,800 | 0.1056% |

All three grids conserve the cross-sectional integral to within 6.85 × 10⁻⁹. Comparison includes 1, 5, 20, 30 and 50 km. The ground diagnostic is an average over the innermost two lateral cells and the first vertical cell. The rendering averages 4 × 4 native cells on each fine plane. The browser linearly interpolates those saved display values in three dimensions. Width and height have fourfold visual exaggeration in the web view. These choices do not alter the error or conservation calculation. [Numerical verification and native-field hashes](verification.json).

## Reproduce

Set WIND_PYTHON to a Python 3 interpreter with NumPy, SciPy and scikit-image, and FOAM_BASHRC to the OpenCFD v2512 environment. Use a fresh destination for each job. Allow approximately 0.9 GB for the native outputs. The snapshots may include other post-processing fields written by the installed version.

```sh
./run.sh solutions/coarse coarse
./run.sh solutions/medium medium
./run.sh solutions/fine fine
"$WIND_PYTHON" verify.py solutions
python figure.py
```

The optional figure uses Matplotlib and the Latin Modern fonts through a local LaTeX installation. Figure labels and captions are provided in Italian and English.
