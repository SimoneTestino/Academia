# Six days of continuous tracer transport in Val Bormida

**A test of sensitivity to the wind and location of an assumed source.** Two possible release points are run separately on the same relief and with the same constant mass flow. The simulation begins at 00 UTC on 3 December 2026 with no tracer in the air. We compare 5–8 December after 48 hours of numerical conditioning. The [design](PLAN.md) and [wind audit](WIND_AUDIT.md) precede the corresponding calculations.

## Which release contributes more?

Each number is the mean in the lowest model cell at the monitoring address during the same 96 hours. Units are µg/m³ for a continuous release of 1 g/s of passive tracer. The table contains **conditional model results**. A station did not measure these contributions.

| Wind reconstruction | Release | Mazzucca | Bragno | Villa Sanguinetti |
| --- | --- | ---: | ---: | ---: |
| WRF with regional observations | Ferrania | 0.030956 | 0.048971 | 0.025844 |
| WRF with regional observations | Cengio | 0.039961 | 0.033852 | 0.000678 |
| ICON-2I with previous local readings | Ferrania | 0.035863 | 0.076807 | 0.033667 |
| ICON-2I with previous local readings | Cengio | 0.016305 | 0.009097 | 0.000701 |

At Bragno and Villa Sanguinetti the mean is higher for Ferrania in both reconstructions. **At Mazzucca the order reverses.** This remains true when each cell is replaced by the mean over the same nine-cell neighbourhood. Relative magnitudes at a single address depend strongly on the grid, the source profile and the meteorological input. Neither four days nor two reconstruction choices establish an annual ranking of sites.

Read the [signed differences and mass budgets](data/assessment.json), the [hourly records](data/runs/) and the [interactive reconstruction](https://colivingliguria.pages.dev/library/environment/incinerator/quality?lang=en#hourly-flight). The map shows tracer present at the **end** of the selected hour, the table the **mean during** that hour. A streamline shows the horizontal wind in the first model layer. A volume can persist from earlier winds and pass through other layers.

## What did the wind instruments actually see?

The regional calculation excludes the simultaneous observations at Dego, Cadibona and Savona. The second reconstruction uses surrounding observations and previous readings from those three instruments. Thus their current values are temporally withheld but these sites are familiar to that method. **Mazzucca is geographically withheld**, including its past. We match the wind by coordinate and interval before checking the tracer. A calm means a speed below 0.5 m/s.

| Instrument | Hours | Regional speed error | With local history |
| --- | ---: | ---: | ---: |
| Dego Girini | 144 | 69.3% | 22.2% |
| Cadibona | 144 | 25.5% | 15.7% |
| Savona | 144 | 66.5% | 11.5% |
| Mazzucca | 144 | 139.3% | 52.1% |

Speed error is the sum of absolute speed differences divided by the sum of observed speeds. Zeros remain in the sample. This avoids dividing by each near-zero reading. The pooled error with history is 15.3% on the three temporally withheld sites. Dego still exceeds the project's 20% target and neither field is adequate for the calm regime at Mazzucca. With history the field detects **1 of 68 calms** there. On 62 of the 68 measured calm hours all nine neighbouring model cells indicate at least 0.5 m/s. Moving the reading point alone is therefore unlikely to resolve the problem.

* [Matched wind scores](data/wind-check.json) include signed bias, vector and angular errors, false alarms, alignment checks, and Piedmont sensors. Hour labels, available days, flags and sampling intervals differ by network. Compare periods and counts before comparing scores.
* [Spatial supports](data/spatial-support.json) include cell-centre and interpolated values. Ground elevations and instrument heights remain separate. The first layer is centred about 10 m above model terrain. The [availability audit](data/availability.json) records what [Ferrere](https://retelimet.centrometeoligure.it/stazioni/meteo-cairo-montenotte/web/home.php?station=cairo-montenotte) and the [OPAS catalogue](https://opas.isprambiente.it/ws/) actually supplied when queried. An empty response cannot establish that the sensor never ran.
* [Network records and station series](../../WRF/Verification/) contain the earlier measured-data checks. The [wind projection](../Assimilation/) and [instrument history](../Assimilation/Instrument_History/) explain the split and limitations.

## Why keep the hours before a measurement?

In the 5 December interval 02–14 UTC, between 19.6% (ICON with local history) and 28.7% (regional WRF) of the mean Cengio tracer at Bragno had already been emitted before 02 UTC. These are paired calculations with and without the previous release, under the same changing wind. They demonstrate that the field at the beginning of a comparison matters. The values are not uncertainty limits.

Each history has 144 hours, a companion beginning on 5 December has 96, and matched 12-hour controls run on 5 and 8 December at 60 and 30 s. Across the four combinations there are 24 integrations covering 1,152 one-hour advances. The maximum absolute relative error on their complete mass balances is below 6.2 × 10⁻¹¹. This is a numerical consistency check only.

## Source and atmosphere

The horizontal domain covers 121 × 130 km, with 1 km cells, 13 layers and a lid at 4 km above sea level. The [weather records](data/atmosphere.json) retain the 145 successive WRF input times. Hourly wind components are projected onto the finite-volume grid in OpenFOAM v2512. The [projection register](data/projections.json) keeps hashes of the velocity and the face flux used for transport. The WRF thermodynamic profiles and the vertical mixing diagnostic are shared. ICON-2I is the background for the second **wind** calculation.

The release is a reference stack of 60 m, with a temperature of 140 °C at the outlet. Neither these dimensions nor the assumed points are specifications of an approved installation. The projected wind at 60 m sets the azimuth and participates in the [hourly transfer](data/handoff.json). The industrial runs provide profiles within their tested wind range. Outside that range, the calculation uses a separate plume-rise estimate where solvable. Under 0.5 m/s the weak-wind fallback retains the nominal stack height and applies no horizontal offset. Do not equate this rule with a verified low-wind thermal solution.

| Wind | Site | Heated CFD bracket | Rise estimate | Weak fallback |
| --- | --- | ---: | ---: | ---: |
| WRF | Ferrania | 118 | 26 | 0 |
| WRF | Cengio | 106 | 38 | 0 |
| ICON-2I with history | Ferrania | 73 | 70 | 1 |
| ICON-2I with history | Cengio | 4 | 136 | 4 |

The two complete histories differ in **both** advection and the stack transfer. Their subtraction does not isolate a single physical cause.

## A mass comparison with the measured air

The [96-hour protocol](MATCHED.md) uses readings from the three Cairo sites during the same hours. Bragno averaged 27.96 µg/m³ of NOₓ expressed as NO₂. At the average operating rate reported at Modena in 2023 (62,404 kg during 8,287 hours), a passive tracer released at Ferrania gives approximately 0.102 µg/m³ with WRF or 0.160 µg/m³ with ICON and local history after volume normalisation. The ratios to the measured mean are 0.36% and 0.57%. They describe **mass scales**. The chemical partition between NO and NO₂, ozone, deposition, plant operations and population exposure are outside the calculation. Neither percentage predicts a change in NO₂ or a health effect.

See the [measured channels](data/matched-inputs.json), [results by site, shift, day, year and support](data/matched.json) and [gas conventions and official source links](../Nitrogen/). A dash is used below the reporting floor of 0.001 µg/m³ per g/s. The unrounded tracer values are retained. The operating rates are from [Arpae, Modena 2023, pp. 9–12](https://www.arpae.it/it/il-territorio/modena/report-a-modena/rifiuti/inceneritore-di-via-cavazza-monitoraggio-ambientale-report-vari/sintesidatifunzionamentoecontrolloinceneritore2023#page=11). Station data are ARPAL via [ISPRA OPAS](https://opas.isprambiente.it/ws/), IODL 2.0, first-level status. The station timestamps are treated as CET interval starts and both adjacent labels are checked.

## Reproduce the reductions

Run from this directory using the parent project's Python environment with NumPy, SciPy and h5py. No solver or network access is required for these checks.

```sh
project=$(cd ../../../.. && pwd)
python scripts/assess.py
python scripts/same_hours.py "$project"
```

For the optional native replay use the [transient solver setup](../) and [wind panel setup](../Assimilation/). Set `NATIVE`, `CONDITIONED`, `stage`, `cache`, `mixing` and `work` to the native mesh, conditioned cases, prepared assimilation stage, observation cache, weather workspace and separate continuous scratch directory. The cache includes the ICON files under `icon`. Keep the environment of the earlier cases. Dated WRF data come from the [Università degli Studi di Napoli Parthenope archive](https://data.meteo.uniparthenope.it/files/wrf5/d02/history/). A full replay needs several GB. The commands below generate missing working fields and check them against the published records.

```sh
mkdir -p "$work"
python scripts/window.py "$project" "$cache"
python scripts/atmosphere_flow.py "$project" "$cache" "$stage" "$NATIVE" "$mixing" "$work"
python scripts/handoff.py "$project" "$cache" "$CONDITIONED" "$work"
python scripts/evolve.py "$project" "$NATIVE" "$CONDITIONED" "$work"
python scripts/wind_check.py "$project" "$cache" "$stage" "$NATIVE" "$mixing" "$work"
python scripts/support.py "$project" "$cache" "$stage" "$NATIVE" "$mixing" "$work"
```

With the original dated OPAS inputs add `--obs "$cache"` to `same_hours.py`. The archive is rolling. `availability.py` requires the 17 December snapshots of the public LIMET and OPAS services. The website playback is generated with `six_days.py` and verified against [the payload hashes](data/playback.json). `volume_series.py` uses Blender's Python with OpenVDB. Both exporters take the [regional mesh](../../data/mesh.npz), the same continuous scratch path and an output directory. The original cell totals remain authoritative. Web quantisation and the conservative redistribution onto 25 m display levels for Blender add no meteorological resolution.
