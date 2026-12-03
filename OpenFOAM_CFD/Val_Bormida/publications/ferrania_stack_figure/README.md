# Ferrania stack-temperature study

A hypothetical waste-to-energy facility on surveyed terrain at Ferrania, Val Bormida. The burgundy volume shows the temperature excess of a continuously supplied hot jet in calm air. Blender supplies the facility, terrain and camera. Each image ray samples the axisymmetric temperature field from the [OpenFOAM reference stack](../../thermal/industrial_stack). One metre in the calculation corresponds to one metre in the scene.

![Hypothetical industrial facility on Ferrania terrain, with the computed warm jet shown in burgundy above a slender chimney](ferrania-stack.jpg)

## Reading the figure

The reference outlet is 60 m above ground, with an equivalent diameter of 2.612 m. The imposed outlet temperature is 140 °C and the ambient air temperature is 10 °C. The underlying case uses the finer mesh at 100 s of numerical integration. Burgundy opacity increases with the integral of the temperature excess along the viewing ray. It communicates the shape of the warm jet. Pollutant concentration, atmospheric transport and receptor response require separate models. The buildings and terrain supply the geographical context for this calm-air case. Their aerodynamic effects would require a coupled calculation.

The Ferrania buildings illustrate the waste reception, boiler, turbine and flue-gas treatment stages. Their arrangement is hypothetical. The photographed landscape is drawn from an actual aerial survey. Ordinary geometric perspective and the opaque terrain and buildings determine which parts of the field the camera can see.

## Reproduce the illustration

The four inputs in this directory are sufficient to recreate the scene, camera-depth data and image offline. The original OpenFOAM case and results audit are linked above. Rendering was verified with Blender 5.2.1, three CPU threads, Python 3.13, NumPy, Pillow and SciPy.

```sh
python3 -m pip install numpy scipy Pillow
python3 verify_inputs.py
blender --factory-startup --disable-autoexec -b -t 3 --python-exit-code 1 -P render.py
python3 compose.py
```

Open `build/val-bormida-industrial-study.jpg` to see the result. The terminal and `build/figure-receipt.json` report the source checksum, camera registration, visible thermal-pixel count and file hash. Denoising, Blender and JPEG implementations can introduce small cross-platform differences. Four input hashes are portable. The projection check requires that the scalar field and Blender agree on the outlet location to within 0.02 pixel. The field checks compare centreline and off-axis temperatures and verify that samples beyond the domain contribute zero.

## Sources and reuse

| Material | Origin and transformations | Terms |
| --- | --- | --- |
| `terrain.npz` and `contours.json` | Regione Liguria DTM 2023, M2056:L6952. A 2 km square was extracted at the original 5 m spacing in EPSG:3003. The displayed mesh samples every second input cell. The hypothetical construction pad has a 12 m taper. The 5 m contours are draped over the display mesh. The local origin and source checksum are in [inputs.json](inputs.json). | Regione Liguria, CC BY. The [regional product page](https://www.regione.liguria.it/homepage-opendata/opendata-per-tipo/opendata-cartografia/item/22047-dtm-modello-digitale-terre-edizione-liguria-2017.html) does not identify a licence version. |
| `aerial.jpg` | AGEA, 2022 aerial orthophotography. A local Ferrania detail and surrounding corridor were reprojected to the same display mesh and converted to compressed, high-key greyscale. | AGEA, [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). [Official orthophoto metadata](https://geodati.gov.it/geoportale/visualizzazione-metadati/scheda-metadati?metadataid=agea%3AOI%3ADATEVOLO%3Am001+-++-+2026-09-25+12%3A42%3A55). |
| `thermal-field.json` | Original numerical output of this project's [axisymmetric stack case](../../thermal/industrial_stack). Real-stack scale and operating assumptions are drawn from [Falocchi et al. (2020)](https://essd.copernicus.org/articles/12/277/2020/). The JSON contains numerical model output, with axes in metres and temperatures in °C. | The project distributes its original code and documentation under [MIT](../../LICENCE-CODE). The separately published Bolzano measurement archives retain their own [dataset terms](https://doi.org/10.1594/PANGAEA.898761). |
| Buildings | Original illustrative geometry. Equipment categories follow the [JRC Waste Incineration BREF (2019), chapter 2](https://publications.jrc.ec.europa.eu/repository/bitstream/JRC118637/jrc118637_wi_bref_2019_published.pdf). | See the [project code licence](../../LICENCE-CODE). Retain the Liguria and AGEA attributions when reusing the geographical layers or the composite image. |

Simone Testino / Coliving Liguria · independent, AI-assisted research illustration.
