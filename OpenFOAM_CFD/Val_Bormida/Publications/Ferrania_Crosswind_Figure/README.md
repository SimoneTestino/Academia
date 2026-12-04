# Ferrania · a continuous tracer in a crosswind

A continuously supplied marker leaves a 60 m reference stack and moves across the Ferrania terrain under a 3 m/s imposed wind. Burgundy shows the core of the computed plume. The lighter band makes the diluted outer portion visible. All four cameras show the same three-dimensional numerical solution. The plume continues above the crop in both front elevations and towards the right in the two side views.

![Front of the hypothetical facility, with its receiving bays and continuous tracer plume over the Ferrania terrain](assets/front-wide.jpg)

[Compare the closer front elevation](assets/front.jpg) · [Compare the valley panorama](assets/balanced.jpg) · [Open the more oblique perspective](assets/dilution.jpg) · [Inspect the native case, field and numerical checks](../../Transport/Stack_Crosswind/)

## Physical interpretation

The OpenFOAM case transports a dimensionless passive tracer in a neutral, isothermal flow over the graded Ferrania terrain. Its local downwind axis points 35° clockwise from EPSG:3003 grid north. The injection patch has the equivalent area of a circular outlet 2.612 m across. The source supplies a steady flow of 42.32 m³/s at 7.9 m/s. The plant is illustrative. Its buildings are present in the architectural scene, while the registered CFD ground and reference stack determine the simulated boundaries. The figure contains no species-specific concentration, air-quality-station prediction or measured environmental release.

Camera position and transfer settings are recorded for each perspective. Pixel colour integrates marker along the viewing ray. In particular, distance along the angled plume on the page cannot be used to infer a change in ground elevation. Source normalisation, ground coordinates and the entire native scalar grid are available in the linked case.

The fine run contains 139,280 cells. Between sections at 19.1 m and 201.5 m downwind, the central 90% of integrated tracer widens from 10.4 m to 27.6 m. The cross-sectional centroid rises from 69.6 to 78.0 m above the stack base across the same interval. These native section statistics provide a spatial scale independent of the camera or opacity curve. The signed flux closure is 0.0317% in absolute terms. [Native fine-grid checks](../../Transport/Stack_Crosswind/processed_data/ferrania/checks.json).

## Visual transfer

Let $c=C/C_0$ be the calculated tracer fraction in a cell. For each of the two bands we integrate the field above its own threshold on the portion of the camera ray inside the supported CFD field and before the first opaque surface. Its colour opacity is

$$
\alpha = 1 - \exp\left[-k\int \max(0,c-c_*)^p\,\mathrm{d}s\right],
$$

where $s$ is measured in metres. The light band is composited first, the dark core second. The RGB values encode optical visibility and have no direct chemical or thermal interpretation.

| View | Light band $(c_*,p,k)$ | Core $(c_*,p,k)$ |
| --- | --- | --- |
| Front elevations and balanced | 0.001, 0.65, 0.35 m⁻¹ | 0.055, 0.85, 1.65 m⁻¹ |
| Oblique | 0.0015, 0.65, 0.43 m⁻¹ | 0.052, 0.85, 2.10 m⁻¹ |

Each ray is sampled at 0.55 m intervals. The final partial interval receives its actual length. The renderer intersects the field with opaque scenery using the Blender depth pass. It checks the vertical model coordinates against physical heights in each terrain-following column before interpolation. For the fine-grid cells above the 0.001 display threshold, assigning horizontal centres to the regular model axes introduces at most 0.035 m in x and 0.002 m in y. The renderer uses the physical vertical coordinate, whose deviation from a nominal layer reaches 0.498 m in these cells. It also checks that the visible downwind computational boundary projects outside the image. Concentrations below the chosen lower band remain in the native data. A depth-dependent high-key treatment keeps distant geographical features legible in the monochrome background.

The [four rendered views](assets/) share one CFD field. The [numerical records](data/) contain the image and field fingerprints, optical settings, front-camera checks and native Blender scene metadata. The [rendering scripts](scripts/) read the field and the terrain, build the scene, and check its projection.

## Reproduce

From this directory run `./scripts/reproduce.sh` with Blender, Python, NumPy, Pillow and SciPy installed. Set the environment variables `BLENDER` or `PYTHON` for installations outside the command path. The script reuses the [public terrain and aerial inputs](../Ferrania_Stack_Figure/data/) and the [fine-grid field](../../Transport/Stack_Crosswind/processed_data/ferrania/field.npz). It requires no network after checkout. The camera, depth pass, images and result receipts appear under `build/`.

The unit tests use a slab of known optical length, a partially occluded slab, complete occlusion and an exact linear vertical scalar above sloping ground. The camera projection is checked independently at the stack lip. Both front views are checked against the three visible receiving-door centres and the downwind limit of the numerical field. The wider front elevation spans 247 m at its focal plane compared with 225 m in the closer front view. Render hashes can differ with Blender or JPEG versions.

## Editable Blender scene

[Download the standalone Ferrania scene for Blender (7.96 MB)](https://github.com/SimoneTestino/Academia/releases/download/val-bormida-ferrania-crosswind-r1/Ferrania_OpenFOAM.blend?download=1). Blender 5.2.1 reopened the release file and verified all 1,678,908 packed scalar samples against the display cache. [Scene file and field fingerprints](data/native-scene.json).

Run `./scripts/build_blend.sh` with the same `BLENDER` and `PYTHON` settings to generate `build/blender/Ferrania_OpenFOAM.blend`. Set `CV_VOLUME_DIR` to an absolute directory to choose another output location. The scene opens on the wider front elevation, facing the receiving bays. A second camera offers the wider valley panorama. Use Blender’s orbit and zoom controls to inspect the cloud freely.

The builder verifies the source-field SHA-256, resamples the scalar at 0.75 m for display and stores its Float32 values and Geometry Nodes inside the file. The monochrome aerial texture is packed. The source CFD field retains its native mesh resolution. The building geometry supplies visual context. A reopened-file test checks the complete scalar array against the prepared cache, the volume node and the packed, portable image path. The rendered JPEG uses the explicit optical ray integral described above. Blender’s viewport lighting can change its appearance on screen.

## Sources and reuse

- Regione Liguria supplied the 2023 5 m DTM, distributed under CC BY with the version unspecified in the regional record. The display mesh samples it at 10 m. AGEA supplied the 2022 aerial orthophotography, distributed under CC BY 4.0. The figure uses a reprojected, monochrome derivative and an illustrative graded pad. Retain both attributions when reusing the geographical layers or a rendered image. [Liguria DTM product](https://www.regione.liguria.it/homepage-opendata/opendata-per-tipo/opendata-cartografia/item/22047-dtm-modello-digitale-terre-edizione-liguria-2017.html) · [AGEA official record](https://geodati.gov.it/geoportale/visualizzazione-metadati/scheda-metadati?metadataid=agea%3AOI%3ADATEVOLO%3Am001+-++-+2026-09-25+12%3A42%3A55) · [Source hashes](../Ferrania_Stack_Figure/inputs.json).
- The original geometric reconstruction includes a reception bunker, tip floor, boiler and convective-pass enclosures, turbine hall, treatment filters, silos, a six-cell air-cooled condenser and the stack. Equipment selection follows the JRC BREF and an engineering elevation showing the process sequence. The architectural drawings serve as references. All meshes in this package are newly drawn. [JRC Waste Incineration BREF, chapter 2](https://publications.jrc.ec.europa.eu/repository/bitstream/JRC118637/jrc118637_wi_bref_2019_published.pdf) · [Eastern Creek, plant elevation, slide 13](https://www.ipcn.nsw.gov.au/sites/default/files/pac/projects/2018/04/eastern-creek-energy-from-waste-facility-ssd-6236/applicant-briefing-minutes-and-presentations/tng_ipc_ppt.pdf#page=13).
- Original code and accompanying documentation follow the [project MIT licence](../../LICENCE-CODE). The provider terms above apply to their inputs and derived geographical materials. Simone Testino / Coliving Liguria · independent, AI-assisted research illustration.
