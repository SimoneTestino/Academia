# Reproduce figures in the Val Bormida technical report

The [current four bilingual plates](Transport_Figures/) show terrain coverage, hourly winds, industrial stack flow and tracer transport through the valley. The [six-day study](../Transport/Coastal_December/Transient/Continuous/) provides the additional station values discussed in the report.

The following tools reproduce the complementary checks in the notebook and the figures from previous editions. Use the date and experimental window printed on each figure when comparing results.

## Ferrania tracer columns for 5 and 8 December

The two-panel report plate shows the thermal-reference results for Ferrania at 08:00 UTC on 5 December and 11:00 UTC on 8 December. Both maps use the same logarithmic colour scale in s/m². Each contour follows the original 61 × 61 terrain vertices. The [plot source](valley_report_figure.py) reads the [two archived columns](../Transport/December_Valley/data/) and reconstructs the ground from the public 100 m elevation raster using the original wind-mesh builder and its December filter.

From this directory, with Matplotlib, TeX Live Latin Modern, `kpsewhich` and the [mesh-builder dependencies](../scripts/requirements.txt) installed, run

```bash
python3 valley_report_figure.py --case-root ../Transport/December_Valley --output-dir /tmp/valley-report
```

The output files are `valley-columns-it.pdf` and `valley-columns-en.pdf`. If a regenerated native wind mesh is available, pass `--terrain-mesh /path/to/mesh_input.npz` to read its ground vertices directly. The shared [Latin Modern plot settings](plot_typography.py) apply to both editions.

## Render the figures

Run the following from this directory. The reference build used Python 3.13, NumPy 2.5.5, Matplotlib 3.11.2, Rasterio 1.5.2, and LuaHBTeX 1.21.0 from TeX Live 2025 with Latin Modern, fontspec and PGF. Install TeX Live’s LuaLaTeX, PGF and Latin Modern packages so that both `lualatex` and `kpsewhich` are on the search path.

```sh
python -m pip install numpy==2.5.5 matplotlib==3.11.2 rasterio==1.5.2
python report_figures.py --lang it --output /tmp/val-bormida-report
python report_figures.py --lang en --output /tmp/val-bormida-report
python -m json.tool /tmp/val-bormida-report/verification.json
python -m json.tool /tmp/val-bormida-report/verification-en.json
```

The [Italian](reference.json) and [English](reference-en.json) reference results cover each PDF as rendered with the reference toolchain, the native terrain percentiles, classified wind hours and thermal-profile checks. TeX and font releases can change PDF bytes across systems. All three plates are fully vector with transparent backgrounds for cream paper. Their native statistics can be compared independently of the typesetting toolchain.

## Terrain differences at Ferrania and Cengio

The two small one-band GeoTIFFs retain every comparable 5 m cell and its original mask. For each cell, the source calculation samples the MASE PST DTM at 25 subcell centres, averages complete sets, and subtracts the regional elevation in metres. The figure displays 25 m block medians, accepted only when all 25 native differences are present. Its cumulative distributions use all 160,000 comparisons at Ferrania and 50,447 at Cengio. The two windows are 2 km by 2 km in EPSG:3003. In the archived index, 12 of 12 intersecting tiles passed acceptance checks at Ferrania, compared with four of 12 at Cengio. The unpaired share at Cengio is 68.47%. Its statistics therefore describe a smaller spatial sample. The vertical datum and survey dates of both products have not been reconciled. The differences include acquisition, sampling and terrain effects.

Credit for the source elevations belongs to Ministero dell’Ambiente e della Sicurezza Energetica, Piano Straordinario di Telerilevamento (CC BY 4.0), and Regione Liguria, DTM edizione 2023 (CC BY). The difference grids, masks, aggregation and plots are independent derivatives. [MASE PST download](https://sim.mase.gov.it/pst/) · [MASE tile index](https://gis.platform.sim.mase.gov.it/portalgis/rest/services/Hosted/Grigliato_lidar/FeatureServer/2) · [Regional DTM and licence](https://www.regione.liguria.it/homepage-opendata/opendata-per-tipo/opendata-cartografia/item/22047-dtm-modello-digitale-terre-edizione-liguria-2017.html) · [Dataset identifiers, tile hashes, projected bounds and regional WCS requests](Report_Inputs/sources.json)

For independent reprocessing, obtain the sixteen accepted DTM tiles listed under `pst_tiles` from MASE in a ZIP. The generator verifies each tile hash, the regional raster and the reprojection, recomputes both signed difference grids, and compares every cell with the distributed figure inputs. The optional `--regional-dir` selects prior WCS responses named `ferrania_5m.tif` and `cengio_5m.tif`. Otherwise the script downloads them from the two recorded public URLs.

```sh
python -m pip install pyproj
python rebuild_height_inputs.py --pst /path/to/MASE_PST_DTM_1m_accepted.zip --output /tmp/bormida-height-inputs
```

## Monthly winds and local measurements

For 2021–2025 the figure reuses the [monthly Dego–Girini observations and classification](../Climatology/Monthly_Regimes) and the [36 local model evaluations](../Climatology/Monthly_Regimes/Neutral_Wind). The denominator is all classifiable hours in the corresponding calendar month. The error plot gives modelled minus observed Dego speed at the selected hours. Each regime’s horizontal stroke is its median. Dego supplies the local observations and the Cadibona station supplies the concurrent inflow for these cases. No annual dispersion or station-concentration inference is made here. ARPAL is the source of the measurements. The processing and qualifications for reuse are documented in the [data attribution register](../DATA-LICENCES.md).

## Continuous tracer in an idealised warm jet

Four compressed native OpenFOAM fields suffice to reproduce the three profiles: the common cell centres and the final dimensionless marker for each inlet run. The generator verifies SHA-256 before reconstructing all three temporary case directories and calling the [native cross-section routine](../Thermal/Flat_Jet/Continuous_Operation/profiles.py). It checks the pooled tracer centroid at 5.4 m downstream against the independently recorded control section. The lateral coordinate in the original diagnostic is 10.5 m from the domain origin. The outlet centre is at 5.1 m. The [case setup and replay instructions](../Thermal/Flat_Jet/Continuous_Operation) describe the idealised domain and temperatures. The final fields are numerical outputs of this study.

## Handbook figure for the Bolzano rank comparisons

After running the [Bolzano replay and site-sensitivity analysis](../Observations/Bolzano_Replay/), run `python validation_figures.py /path/to/processed_data/results.json /path/to/figures`. This reconstructs the two transparent figures in the Italian and English handbook using six aggregate coefficients and the same Latin Modern fonts as the report.

## Handbook wind evaluation

The [wind-audit renderer](../Climatology/Monthly_Regimes/Neutral_Wind/Station_Check/Low_Wind_Audit/#reproduce-the-handbook-figures-and-tables) reproduces the observed calm frequencies, the five Bergalli pairs and the two CFD performance tables from published JSON in English or Italian. It also checks the generated components against a saved HTML edition.

## Reproduce the interactive case catalogue

From this directory, the Python standard library is sufficient to recreate the numerical catalogue used on the air-quality page. The 36 source-free wind cases include the time of the observation at the pass, the wind speed measured and modelled at Dego, and the digest of the original velocity field. Each of the three near-field runs supplies a temperature and vertical velocity profile at four heights. The two calculations have different domains and boundary conditions.

```sh
python model_catalogue.py \
  ../Climatology/Monthly_Regimes/monthly-regimes.json \
  ../Climatology/Monthly_Regimes/Neutral_Wind/assets/index.json \
  ../Thermal/Industrial_Stack/reference.json val-bormida-model-cases.json
```

Compare the resulting bytes with the [case catalogue on the study website](https://colivingliguria.pages.dev/data/environment/val-bormida-model-cases.json).

## Ferrania industrial study

The [Ferrania stack-temperature figure](Ferrania_Stack_Figure/) combines a hypothetical facility, mapped terrain and a native OpenFOAM warm-jet field at their shared physical scale. Its Blender scene generator, camera-depth checks, inputs and attribution are included.

## Ferrania crosswind and dilution

Two [perspectives on the Ferrania plume](Ferrania_Crosswind_Figure/) show the three-dimensional passive-tracer solution over the terrain under a 3 m/s crosswind. The images share a georeferenced field and illustrate its concentrated core and diluted fringes. Source data, camera parameters, optical transfer and reproduction commands are available with the figures.

## Current wind and industrial-jet figures in the engineering report

The bilingual report uses two vector figures. The wind figure pairs observed and reconstructed speed at Dego on the 49 December hours with supported inflow. Symbols show daily means and the labels report the matched hourly counts. The thermal figure projects the connected isothermal surfaces of the fine industrial OpenFOAM field onto the vertical plane parallel to the ambient wind. Both axes have the same physical scale.

The report's LaTeX style defines the page colour with `\definecolor{BormidaReaderPaper}{HTML}{FFF8E7}` and supplies `EEInk` for linework. The two industrial halls use a 0.35 pt `EEInk!32` outline and a fill of 3% ink mixed into the page colour (`EEInk!3!BormidaReaderPaper`). The stack uses `EEInk!62`. The three warm colours match the 16, 30 and 70 °C isotherms in the legend. In the wind plate the dark circle denotes the observation and the blue-ink diamond denotes the reconstruction.

To regenerate the two TikZ files with Python, NumPy and Shapely 2, run the following from this directory. The report supplies the typography and language macros.

```sh
python3 current_report_figures.py \
  ../Climatology/Monthly_Regimes/Neutral_Wind/Station_Check/Low_Wind_Audit/data/december-verification.json \
  ../Thermal/Industrial_Crosswind/data/field.json /tmp/val-bormida-report
```
