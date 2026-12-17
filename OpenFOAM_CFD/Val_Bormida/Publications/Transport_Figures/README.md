# Terrain, wind, stack and valley transport

These four figures in Italian and English use the archived grids and time series in this repository. Read them in numerical order in the [technical notebook](https://colivingliguria.pages.dev/library/environment/incinerator/handbook?lang=en).

| File stem | Quantity | Interpretation |
| --- | --- | --- |
| `survey` | Paired elevations in two 2 km windows | Differences in metres use the [MASE and regional terrain samples](../Report_Inputs/). Hatching means the independent comparison is unavailable. The regional elevation still exists. |
| `wind-hours` | Measured and calculated speeds at three stations | Twelve simultaneous hourly pairs per episode on 5 and 8 December 2026. [The alternative wind field](../../Transport/Coastal_December/Transient/Assimilation/) also uses previous readings at these stations. Assess wind transfer separately at stations withheld entirely. |
| `jet-flow` | Tagged gas fraction and vertical flux distribution | The section interpolates the 3D solution for display. The proportion passing below the 60 m stack lip is computed on the native flux plane 150 m downstream at 3 and 6 m/s. |
| `columns-12h` | Mass per unit ground area after 12 hours | Two sites and two wind episodes share one logarithmic scale. The full vertical column includes tracer aloft. This plate cannot be read as ground concentration. |

The plots use the [12-hour cases](../../Transport/Coastal_December/Transient/). A separate [six-day experiment](../../Transport/Coastal_December/Transient/Continuous/) tests the influence of material already present at the start of the comparison.

## Regenerate the eight PDFs

Use Python with NumPy, Matplotlib, Pillow and TeX Live including Latin Modern, `latex` and `kpsewhich`. Start in the parent directory `Publications`. Keep assertions enabled so the station alignment, grids and simulation receipts are checked.

```sh
python3 -B -m Transport_Figures.scripts.integrated_report_figures \
    ../Transport/Coastal_December/Transient/data \
    ../Transport/Coastal_December/data \
    /tmp/bormida-figures
```

The generator prints SHA-256 for each PDF. For an identical environment, compare the digests against [the reference values](data/plates.json). Differences in TeX, fonts or the PDF backend can change the bytes. The numerical inputs and assertions remain available independently of rendering.
