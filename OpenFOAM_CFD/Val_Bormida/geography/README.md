# Cartography and 3D geometry inputs for Val Bormida

The processing window covers Liguria and Piemonte. The [ARPA Piemonte second-level BORMIDA basin](https://webgis.arpa.piemonte.it/ags/rest/services/acqua/Bacini_idrografici/MapServer/1) defines the geographic selection. The adjacent Orba unit is a separate polygon. The catalogue distinguishes sample stations and instrument types, as well as a few explicitly flagged context stations outside the basin. It selects 2021 census centres and nuclei by the location of their representative point. Population is attached to each full locality. That selection excludes scattered dwellings and production areas. It does not estimate people exposed to emissions.

## Run with current public services

From the repository’s `OpenFOAM_CFD/Val_Bormida` directory use a Python environment with the geographic dependencies and choose new output directories:

```sh
python3 -m pip install -r geography/requirements.txt
python3 geography/run.py capture geography/snapshots/current
python3 geography/run.py build geography/snapshots/current geography/build/current
python3 geography/run.py satellite geography/tiles geography/imagery/current
python3 geography/verify.py geography/build/current --imagery geography/imagery/current
```

The first command that contacts providers requests 28 public resources, including the national ISTAT 2021 locality ZIP (about 20 MiB), official municipal codes, ARPA Piemonte basin and WFD layers, Regione Liguria WFS river/water layers, and agency monitoring feeds. OMIRL uses its ten `/Omirl/rest/stations/{parameter}` endpoints for Pluvio, Termo, Idro, Vento, Igro, Elio, Radio, Press, Neve and Foglie. Station codes reconcile instruments across those inventories. Repeated coordinates must agree within the stated tolerance. The bundled five Ligurian NO₂ station summaries retain their November 2026 period each time. Current inventory timestamps are recorded independently, and raw capture hashes are checked at build time.

The satellite command requests 12 WMS image tiles from EOX, validates the responses, and reprojects the 2016/2017 Sentinel-2 cloudless mosaic onto the exact EPSG:32632 footprint of the 100 m context DTM. It generates a 2,760 × 4,040-pixel image on a 25 m output grid. This map is a historical composite. Output sampling does not establish a native acquisition resolution. Keep `tiles/` for offline replay. These raw rasters and downloaded provider archives are not distributed in Git.

## Inputs and outputs

| Object | How to use it |
| --- | --- |
| `territory.json` | Stations with provider identifiers and categories, selected census localities with year and municipality, and named WFD river geometry. The two regional river registries keep their own identifiers. |
| `Bormida_water_UTM32.geojson` | Mapped wet polygons from Liguria’s regional water layer in the upper-valley survey window. The selection requires at least 10 m of intersection with the mapped Bormida axis. EPSG:32632 coordinates are declared in the file. |
| `water_mesh.npz` | Absolute projected XY and triangle indices. Boundary holes and areas are preserved and checked during triangulation. The XY mesh has no measured water elevations. |
| `context_mesh.npz` and `context_mesh.json` | Terrain XYZ in metres relative to the declared horizontal origin, face indices, and georeferenced UV texture coordinates. Grid spacing 400 m, source DTM supplied in the parent directory at 100 m. Empty samples and faces with missing corners are omitted. The finer regional analysis grid belongs to the underlying dossier. |
| `Bormida_Sentinel2_2016.jpg` and `satellite.json` | Texture, projected footprint, output spacing, orientation, per-tile hashes, full WMS requests and attribution. |
| `receipt.json` | Active capture mode, summary counts and hashes of the generated catalogue and geometry. |

## Historical comparison

The two December 2026 processing paths were checked independently. The 28 original source hashes in `sources.json` identify the historical inputs. With the original responses present under the declared filenames, run `python3 geography/run.py build SNAPSHOT OUTPUT --frozen` and `python3 geography/verify.py OUTPUT --historical`. This refuses any changed byte. Several live endpoints contain rolling observations, and WFS metadata may vary between requests. A fresh public download therefore cannot be assumed to reconstruct the historical bytes. The current acquisition and build are publicly runnable without the original archive.

The project freeze reproduced 86 station records, 446 ISTAT centres and nuclei, 84,875 residents in selected localities of 96 municipalities, and 24 regional WFD records. The 46 mapped wetted polygons produced 10,274 triangles. The context terrain contains 37,574 vertices and 37,131 quadrilaterals. The archived and freshly fetched Sentinel-2 captures yielded the same texture bytes during this verification. `reference.json` records hashes and counts for this comparison.

## Sources and reuse

ISTAT provides the 2021 locality data and official municipality codes under its published terms. Regione Liguria provides the wet polygons and WFD data. Arpa Piemonte provides the basin, WFD, air, weather and monitoring services. ARPAL provides Ligurian weather inventory through OMIRL and the historical five-site air measurements through OPAS/ISPRA. The source manifest links each individual service. Preserve producer names, capture timestamps, units and licence notices with derivative files. The external services may update terms or change availability. [ISTAT licence](https://www.istat.it/note-legali/), [Liguria water mapping](https://srvcarto.regione.liguria.it/geoservices/REST/metadata/scheda_xml/2033), [Liguria WFD network](https://srvcarto.regione.liguria.it/geoservices/REST/metadata/scheda_xml/2326), [Arpa Piemonte terms](https://www.arpa.piemonte.it/note-legali), [OMIRL](https://omirl.regione.liguria.it/).

For the historical satellite layer credit **Sentinel-2 cloudless – https://s2maps.eu by EOX IT Services GmbH (Contains modified Copernicus Sentinel data 2016 & 2017)**. The 2016 mosaic uses CC BY 4.0. Preserve this credit and the reprojection and resampling description when using the texture. Newer EOX releases have their own licensing terms. [EOX licence discussion](https://eox.at/2024/08/sentinel-2-cloudless-2023/).

The 100 m terrain mosaic retains the terms documented in the [parent data attribution](../DATA-LICENCES.md). The MIT code licence applies to original scripts.
