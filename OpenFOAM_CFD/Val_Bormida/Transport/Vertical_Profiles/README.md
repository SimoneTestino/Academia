# Vertical inventory across ten terrain-following layers

Four historical method tests over two model terrains and two wind directions began with a dimensionless tracer occupying a volume between 40 and 80 m above the local ground. There was no continuous inlet, heat input or buoyancy. The initial tracer-weighted volume is 1,600,000 m³ and its vertical centroid is 60 m above ground.

The table reports the height of that centroid above the local terrain. The calculation uses every one of the 16,000 finite volumes for each saved time. Each of the ten layer sums covers the whole 2 × 2 km window. Its centroid height and inventory do not resolve any point or horizontal footprint. An inventory in tracer-weighted cubic metres has no pollutant mass or concentration units.

| Model terrain and wind | At 0 s | At 50 s | At 100 s |
|---|---:|---:|---:|
| Ferrania, NW | 60.00 m | 60.57 m | 59.34 m |
| Ferrania, SE | 60.00 m | 57.46 m | 54.08 m |
| Cengio, NW | 60.00 m | 65.13 m | 71.07 m |
| Cengio, SE | 60.00 m | 58.55 m | 58.51 m |

The [layer-sums table](layer-sums.json) contains the twelve native field hashes and the sums of the dimensionless values across 1,600 cells per layer. The uniform cell volume is 50 × 50 × 40 m³. Multiplying each layer sum by the cell volume gives its tracer inventory, and weighting layer-centre height by that inventory gives the centroid. [Full derived results](profiles.json) include inventory ratios and fractions for each layer.

## Reproduce the reported statistics

Run `python3 derive.py` from this folder. It compares all four cases, three times and ten layers byte for byte with the published results. To write a fresh independent output, run `python3 derive.py --out my-profiles.json`. Python’s standard library is sufficient.

The optional `reduce.py` requires NumPy and an existing archive of the original OpenFOAM cell fields and mesh points. Run `python3 reduce.py /path/to/archived/cases --out reduced.json` to audit the native field hashes, vertical spacing and input layer sums. This compact statistical release contains the horizontal reductions. The full model fields are outside the statistical release.

Sources are the project’s OpenCFD v2512 numerical experiments using the Regione Liguria 2023 DTM and observed wind sectors. [Terrain and monitoring data licences](../../DATA-LICENCES.md). These are independent numerical sensitivity tests with no site-specific source, exposure assessment or inferred thermal rise.
