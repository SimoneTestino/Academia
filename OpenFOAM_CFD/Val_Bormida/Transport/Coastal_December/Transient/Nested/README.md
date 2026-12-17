# Does finer terrain improve the local wind?

The regional calculation follows transport all the way to the coast. Here a smaller window resolves two source areas and three independent anemometer positions. Fixing the incoming weather and comparing the same hours separates some of the effects of terrain, resolution and numerical diffusion.

## What changes at the instruments

The entries are the sum of absolute hourly speed errors divided by the sum of the 24 observed speeds, in percent. The two twelve-hour windows start at 02 UTC on 5 December and at 05 UTC on 8 December 2026. A zero wind reading contributes to the numerator without causing division by zero. No station in this table supplies an observation to the regional analysis used here.

| Location | Wide, 1 km | A, 1 km | B, 250 m | C, 250 m | D, 125 m |
| --- | ---: | ---: | ---: | ---: | ---: |
| Dego Girini | 73.3 | 73.4 | 72.2 | 77.4 | 84.4 |
| Colle di Cadibona | 33.8 | 33.7 | 32.7 | 29.8 | 26.0 |
| Mazzucca | 102.1 | 102.1 | 102.3 | 100.9 | 101.9 |

The exposed pass benefits from the finer grid. At Dego the overestimate on 8 December grows. For that twelve-hour period the measured mean is 2.12 m/s. A gives 4.29 m/s and D gives 4.68 m/s. No row in this test meets a 20% target. The test only covers two weather episodes. The [six-day study](../Continuous/) separately compares different weather inputs and the availability of earlier observations.

See the [design fixed before the calculations](DESIGN.md) and [wind results including signed errors](data/wind-scores.json). The archived horizontal support at a point and the sensor mast height are different issues. The low layer represents air from 0 to 20 m above the numerical terrain. Confirming an anemometer’s real height and exposure remains important.

## What changes in the air near Bragno

We inject a passive tracer at 1 g/s under the same release-height convention. Each value averages twelve hours over the same square kilometre around the reference model cell and the lowest 20 m. Units are µg/m³. These are concentrations in a numerical experiment. They have no direct chemical or health interpretation.

| Date and hypothetical source | A | B | C | D |
| --- | ---: | ---: | ---: | ---: |
| 5 December, Cengio | 0.02610 | 0.00514 | 0.00422 | 0.00124 |
| 8 December, Ferrania | 0.16804 | 0.26276 | 0.25325 | 0.27839 |

A and B use the same parent relief. C and D share the finer smoothing scale. On the first date the response shrinks by a factor of about 21 from A to D. On the second date it grows. Neither ranking by distance nor a universal multiplier captures the change. The absolute values have yet to converge. The [full comparison](data/tracer-scores.json) also carries different source footprints, point cells and neighbourhoods. These local runs leave the regional solution unchanged.

## Inspect the saved runs

From this directory use Python with NumPy, SciPy and rasterio as in the [parent study](../). These checks work offline with the versioned inputs. They verify the original receipts, sample times, station IDs, wind handoff and 336 hourly tracer steps. They do not run the solver.

```sh
python scripts/verify_wind.py
python scripts/verify_tracer.py
```

For the terrain, the [survey](data/survey.json) records the source windows, grid checksums, valid pixels, weighting and gap treatment. Regional DTM services in Liguria and Piemonte supply 5 m heights. For gaps we use Copernicus DEM GLO-30, a surface model. The [exposure study](../Assimilation/Exposure/) documents the services. The archived 125 and 250 m files are processed ground elevations. Check them against the server with `python scripts/surface.py "$terrain_cache" --fetch` in an empty writable cache. Provider changes can prevent a byte match.

## Recompute within a separate working copy

First reproduce the [regional replay](../#reproduce-the-fields) through the wind sequences, tracer histories and terrain comparison using OpenFOAM v2512. Keep the two matched wind sequences and native cases. Run the following in a disposable copy of this directory so the original receipts stay available for comparison. The project root is `Val_Bormida`. Use absolute paths throughout.

```sh
mkdir -p "$work/nested" "$work/traces"
python ../scripts/traces.py "$NATIVE/wind-5/mesh_input.npz" "$series/regional" ../data "$work/traces"
python scripts/local_flow.py "$project" "$NATIVE" "$wrf" "$CONDITIONED" "$work/nested" "$STATIONS"
python scripts/verify_wind.py --reference --project "$project" --native "$NATIVE" --wind-traces "$work/traces" --regional "$series/regional"
python scripts/verify_wind.py
python scripts/local_flow.py "$project" "$NATIVE" "$wrf" "$CONDITIONED" "$work/nested" "$STATIONS" --tracer
python scripts/verify_tracer.py
```

Each case uses the same archived atmospheric input before pressure projection. The local calculation repeats the projection inside a different horizontal domain. It therefore tests a one-way change in resolution, with no feedback to the coastal calculation. The grid assertions deliberately reject different fluxes, locations or timestamps. The fixed source footprint distributes injected mass across smaller cells. Compact-source trials place it in a single horizontal cell.
