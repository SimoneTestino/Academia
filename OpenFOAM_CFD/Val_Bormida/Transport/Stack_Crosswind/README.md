# A continuous near-field jet in crosswind at Ferrania

A square outlet at 60 m above an illustrative level pad supplies a passive marker to a prescribed crosswind. OpenCFD OpenFOAM v2512 solves the neutral, constant-density, isothermal air velocity, pressure and turbulence fields with simpleFoam and standard k–ε closure. The native scalarTransport function solves steady advection and diffusion with the corrected face flux and effective diffusivity ν + νₜ/0.7. The inlet marker equals one and the ambient inlet equals zero. Display values are dimensionless fractions of the inlet marker. The model tests initial turning and spreading under momentum and turbulent mixing over 285 m. Thermal buoyancy, building wakes, chemistry, deposition and measured pollutant concentrations lie outside this calculation.

## Geometry and forcing

The axis origin is at the stack base. The local positive x axis points downwind at 35° clockwise from grid north in EPSG:3003, y points left of the wind, and z is height relative to the pad at 360 m in the regional DTM. The numerical domain covers −45 to +240 m downwind, ±55 m crosswind and up to 150 m above the reference pad. The inflow is prescribed at 3 m/s toward positive x and the mouth supplies air vertically at 7.9 m/s. These are scenario boundary conditions. The 60 m reference height and discharge speed follow the Bolzano experiment. The circular-equivalent diameter of 2.612 m is inferred from the nominal hot flow under the conditions recorded in the associated thermal case. Here the square mouth has the same area (side 2.315 m to three decimals) and the model prescribes the resulting 42.320 m³/s of isothermal air. The mass and buoyancy flux of a hot exhaust would differ. [Bolzano experiment, section 2.1 and table 3](https://essd.copernicus.org/articles/12/277/2020/)

The ground and stack walls are no-slip, the sides and lid use slip and the downstream pressure is fixed. The inlet turbulence intensity and length scale are 7% and 5 m for the crosswind, and 5% and 0.07 circular-equivalent diameters for the jet. The inlet is uniform and develops over the 45 m upstream fetch. An atmospheric boundary-layer profile for a particular weather event would require additional observations. Final fields are steady RANS solutions and iteration numbers denote nonlinear iterations.

The southwesterly source sector is a scenario choice. Dego–Girini recorded southwesterlies in 561 of 40,326 classifiable hours over 2021–2025. This 1.39% refers to its entire 45° sector at all speeds. The frequency of the specific 3 m/s forcing at Ferrania remains unknown. [Monthly wind inventory](https://github.com/SimoneTestino/Academia/blob/main/OpenFOAM_CFD/Val_Bormida/Climatology/Monthly_Regimes/monthly-regimes.json)

Both scenarios use the same generator, boundary values and mesh densities. The flat case is a reference. The terrain scenario warps ground-level vertices to the 10 m Ferrania grade derived from the native regional 5 m DTM, with the schematic building pad and its 12 m transition included. The deformation tapers linearly to zero at z = 60 m, preserving the outlet area and all cells above the lip. The illustrative halls visible in the figure are excluded from the CFD. The low relief on this particular 285 m section limits what this comparison can reveal about a full valley. Terrain credit: Regione Liguria, M2056:L6952, 2023 edition, CC BY as stated by the provider. [Regional data product](https://www.regione.liguria.it/homepage-opendata/opendata-per-tipo/opendata-cartografia/item/22047-dtm-modello-digitale-terre-edizione-liguria-2017.html) · [National metadata record](https://geodati.gov.it/geoportale/visualizzazione-metadati/scheda-metadati?metadataid=r_liguri%3AD.2056)

## Numerical checks

The orthogonal reference and terrain meshes have 46,424 and 139,280 fluid cells, with respectively 4 × 4 and 6 × 6 cells across the mouth. The scalar uses limitedLinear advection with a boundedness check on the native result. The accepted scalar solves use 0.25 equation relaxation with up to three scalar corrections per flow iteration. The first calculation at 0.75 relaxation on the coarser flat grid produced a 4.51% scalar flux discrepancy and was rejected.

The check calculates volume flux and scalar advection on native faces, includes diffusive scalar flux at Dirichlet boundaries, and compares consecutive late fields weighted by cell volume. The terrain checks use native face geometry, face-owner cells, actual cell centres and OpenFOAM cell volumes. Lateral width is reported both as the weighted standard deviation and as the 5th–95th percentile spread of the cross-sectionally integrated marker. Values at the ground, lid and side diagnostics refer to adjacent cells. Finite output at the downstream boundary is expected for a continuous source.

## Ferrania result

The finer terrain mesh turns the initially vertical jet downwind. Slab diagnostics from both grids are interpolated to the same four x positions. Height is measured from the stack-base plane. The central 90% interval is evaluated from the lateral distribution of the area-integrated scalar in each cross-section.

| Downwind (m) | Marker centroid height (m) | Lateral standard deviation (m) | Width containing central 90% (m) | Peak C/C₀ |
| ---: | ---: | ---: | ---: | ---: |
| 20 | 69.65 | 3.36 | 10.47 | 0.1741 |
| 100 | 75.35 | 5.65 | 17.69 | 0.0705 |
| 150 | 76.95 | 7.07 | 22.69 | 0.0530 |
| 200 | 77.95 | 8.45 | 27.47 | 0.0414 |

At 200 m the finer terrain grid places the centroid 0.85 m lower than the coarser one. On the finer grid the centroid over the local terrain is 1.70 m lower than over the flat reference. The terrain beneath the numerical domain ranges from −6.00 to +4.27 m relative to the pad. These comparisons describe sensitivity to the mesh and to this short segment of terrain. No independent observed plume trajectory or concentration transect was used to validate the result.

The finer terrain run closes the integrated tracer balance to 0.0317% of the supplied tracer. Air volume flux closes to 0.156% of the outlet jet flow. The volume-weighted relative L¹ difference between the fields at iterations 600 and 1200 is 0.153%. Peak marker fractions are 0.0350 at the downstream face, 6.23 × 10⁻¹¹ in the ground-adjacent cells, 1.38 × 10⁻⁸ adjacent to the lid and 1.79 × 10⁻⁶ next to the sides. Near-zero values in these 285 m scenarios have no interpretation as ambient chemical concentrations or long-range ground deposition. [Two-grid Ferrania diagnostics](processed_data/ferrania/checks.json) · [Terrain and flat comparison](processed_data/comparison.json) · [Native-grid field for rendering](processed_data/ferrania/field.npz)

## Reproduce

Use Python 3.10+ and a NumPy installation. Source the OpenCFD v2512 environment using FOAM_BASHRC and identify the NumPy interpreter with an absolute NUMPY_PYTHON path. The default executable python3 builds dictionaries using the standard library. Run each solve in a fresh destination. The source terrain derivative must have SHA‑256 211476deda0691cd05a978814e663a4f56ddacae16948ae21755a0ffc944859c. Its original 5 m source grid has SHA‑256 8d36368fbb5eb439f5a9c3bc418f6e0fac2990d8874087cc57e8ce54483aa78e.

```sh
export FOAM_BASHRC=/path/to/OpenFOAM-v2512/etc/bashrc
export NUMPY_PYTHON=/path/to/python-with-numpy
terrain=data/ferrania-grade-10m.npz
./run.sh runs/flat4 coarse 1000
./run.sh runs/flat6 base 1200
./run.sh runs/terrain4 coarse 1000 "$terrain"
./run.sh runs/terrain6 base 1200 "$terrain"
"$NUMPY_PYTHON" check.py runs/flat4 runs/flat6 processed_data/flat
"$NUMPY_PYTHON" check.py runs/terrain4 runs/terrain6 processed_data/ferrania
"$NUMPY_PYTHON" compare.py processed_data/flat/checks.json processed_data/ferrania/checks.json processed_data/comparison.json
```

The compact NPZ fields have axes in metres and arrays ordered z, y, x. C contains native finite-volume cell means, with NaN inside the solid. The terrain file also exports the native physical coordinate of each fluid cell centre in x_physical_m, y_physical_m and z_physical_m. Below 60 m, use these physical coordinates when sampling the solution. A visual opacity threshold selects a visible portion of the continuous field. It is independent of emissions, meteorology and numerical mesh settings.
