# Source-free wind across the Bormida and Orba hydrographic units

One uniform inflow, measured at Colle di Cadibona at 16:00 UTC on 10 January 2022, drives this terrain-following test. OpenCFD v2512 potentialFoam corrects the face flux for continuity over a 121 × 130 km rectangular computational domain. The complete BORMIDA and ORBA second-level ARPA Piemonte polygons lie inside the computational boundary. The presented geometry follows the water divides. It includes 440 sampled streamlines. The outer domain also includes the full geometric 50 km circles from both *test-tile centres*. These circles measure model coverage only.

There are 242 × 260 × 12 cells, with 500 m horizontal spacing and a horizontal lid at 4,500 m EGM2008. Copernicus GLO-90 is a digital surface model. Its vegetation and built structures contribute to the surface. Ground vertices use reprojected mean elevation and 400 m Gaussian smoothing. This source is vertically consistent across the outer domain. The uniform inflow uses the reported near-surface wind at the pass, extended through the boundary. The ground and lid are impermeable slip surfaces. The inviscid, irrotational approximation resolves terrain deflection under those assumptions. It omits drag, thermal stratification, turbulent diffusion and any stack source. A single hour provides no monthly climatology. The 36 inner RANS cases remain a separate experiment.

The native checkMesh passes. The log reports continuity error 1.41 × 10⁻¹² and interpolated velocity error 3.18 × 10⁻⁶. These numbers measure solver behaviour. An independent meteorological validation of the outer flow is still required. [Native solver summary](result.json) · [Coverage, station sampling and velocity hash](verification.json).

## Reproduce

Use the Python dependencies for terrain and regional wind plus Shapely 2.1 or later. Set FOAM_BASHRC and WIND_PYTHON as in the main backend. The frozen terrain and forcing are included. terrain.py optionally reacquires the source tiles and rebuilds the terrain.

```sh
python terrain.py raw-glo90
./run.sh native forcing.json
python view.py native ARPA_Bormida_Orba.geojson
python overview_paths.py view.json
```

The opening 3D view selects 44 of the 440 exported streamlines. The selection favours paths that traverse previously under-represented 2 km map cells. Together the selected paths visit 627 of the 689 cells crossed by any path. This count describes the cartographic sample and carries no meteorological or exposure weighting. The command above prints the original zero-based path indices and the velocity-field digest. All 440 paths remain available in the viewer.

The stored ARPA polygons are credited to Agenzia Regionale per la Protezione Ambientale del Piemonte. The terrain raster and mesh are **produced using Copernicus WorldDEM-90 © DLR e.V. 2010-2014 and © Airbus Defence and Space GmbH 2014-2018 provided under COPERNICUS by the European Union and ESA; all rights reserved**. [Copernicus DEM obligations](https://dataspace.copernicus.eu/explore-data/data-collections/copernicus-contributing-missions/collections-description/COP-DEM) · [Dataset DOI](https://doi.org/10.5270/ESA-c5d3d65) · [ARPA Piemonte basin geometries](https://webgis.arpa.piemonte.it/ags/rest/services/acqua/Bacini_idrografici/MapServer/1) · [ARPA Piemonte attribution terms](https://www.arpa.piemonte.it/note-legali) · [ARPAL weather access](https://ambientepub.regione.liguria.it/SiraQualMeteo/script/PubAccessoDatiMeteo.asp).
