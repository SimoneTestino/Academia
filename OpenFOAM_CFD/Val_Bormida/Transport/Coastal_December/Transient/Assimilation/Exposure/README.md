# Elevation at the instrument and transfer to an unseen site

[Station tests](../) · [Survey](DESIGN.md) · [Transfer specification](MODEL.md)

A map can resolve individual slopes even when the wind grid averages them away. We read terrain at the registered coordinates, without relocating an instrument to a cell of similar elevation. Of 43 surveyed locations, four illustrate the distinction.

| Location | Register, m | Nearby native 5 m pixel, m | Interpolated regional model ground, m |
| --- | ---: | ---: | ---: |
| Dego–Girini | 450 | 445.0 | 432.4 |
| Colle di Cadibona | 385 | 379.0 | 298.3 |
| Mazzucca | — | 338.0 | 371.0 |
| Saliceto–Bergalli | 385 | 386.3 | 472.2 |

The [terrain ledger](data/terrain.json) contains the coordinates, native pixel offsets, data-provider requests, checksums and directional slopes. The horizontal pixel spacing does not specify vertical accuracy. Register elevations may be rounded. Mast height and exposure to buildings or trees need separate evidence.

## Does local topography help at another station?

For each of 19 Ligurian targets we exclude its entire history, nearby stations within 1 km and the three main check stations from training. Donor data run from May through November 2025. All methods use the same eligible hours. A regional forecast, a fitted scale, a weather model and a version with terrain features are tested separately.

| Absolute speed error / total observed speed | Pairs | Regional | Scale | Weather | Weather and terrain |
| --- | ---: | ---: | ---: | ---: | ---: |
| December 2025 – November 2026 | 147,914 | 44.53% | 45.32% | 49.90% | 51.45% |
| 1–15 December 2026 | 6,783 | 43.48% | 44.71% | 46.73% | 49.61% |

The [terrain estimator](data/scores.json) misses all 3,814 observed calms in the year and gives 293 false ones. It is rejected for transport. This is a test of statistical transfer across instruments. A separate numerical experiment varies the terrain supplied to the pressure solution. The regional reference here uses bilinear interpolation at each coordinate, which differs from the nearest-cell annual comparison.

## Sources and checks

* [Regione Liguria, elevation maps](https://geoportal.regione.liguria.it/progetti/dtm%2C-acclivit%C3%A0%2C-esposizione-dei-versanti.html), regional service in EPSG:3003.
* [Regione Piemonte, DTM 5 m 2009–2011](https://www.geoportale.piemonte.it/geonetwork/auth/api/records/r_piemon%3A224de2ac-023e-441c-9ae0-ea493b217a8e), regional service in EPSG:32632.
* [Network and annual weather inputs](../../../WRF/Verification/ICON/). Native rasters and observation histories stay with the providers.

Use the parent environment with Rasterio and PyProj. Set `DEM` to a local cache outside the checkout. The first command requests small survey windows. Omit `--fetch` to check an existing cache offline.

```bash
python scripts/terrain.py "$project/Transport/Coastal_December" "$DEM" --fetch
python scripts/transfer_exposure.py "$project" "$ICON"
```
