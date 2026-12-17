# Weak winds and the thermal contrast across the valley

Can temperatures measured at different elevations help identify a calm hour at Mazzucca? The distinction matters because a well-ventilated pass can coexist with weak winds on the valley floor. See the [predeclared comparison](DESIGN.md).

## Measured contrast

From 1 November to 15 December 2026 there are 1,079 paired hours under the working time convention. The outcome is a recorded speed below 0.5 m/s at Mazzucca. The two thermometers are at different places. They do not form a vertical sounding above the wind instrument.

| Simultaneous readings | Paired hours | Calm hours | Calm frequency |
| --- | ---: | ---: | ---: |
| Montenotte Inferiore warmer than Ferrania | 170 | 81 | 47.6% |
| Equal or cooler | 909 | 128 | 14.1% |

The result is consistent with weak mixing, although the contrast misses 128 of the 209 calms. In the shorter six-day transport sample all 20 hours with the warmer upland instrument are calm, as are 48 of the 124 other hours. The longer record shows why the short result should not be extrapolated. Adjacent observations within one episode are correlated.

## Does it predict the transitions?

The [measured data and time splits](data/measured.json) include the clock sensitivity. Use a common subset to avoid midnight leakage across the split. Fit November only (717 hours, 82 calms). Score December separately (356 hours, 125 calms). The probability score is the mean squared difference between the estimated probability and the binary event. Smaller is better.

| Information used | Brier score | Calms detected | False alarms | Onsets / 16 | Recoveries / 16 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Repeat previous state | 0.08989 | 109 | 16 | 0 | 0 |
| Time of day and concurrent Dego and Cadibona wind | 0.26030 | 0 | 0 | 0 | 16 |
| Also include thermal contrasts | 0.23611 | 11 | 18 | 2 | 14 |
| Wind and time with previous Mazzucca reading | 0.09125 | 104 | 12 | 0 | 4 |
| All inputs | 0.08694 | 99 | 9 | 1 | 7 |

The complete model improved on the model with the previous reading and no thermal contrasts on 8 of 15 days. A one-hour offset can remove the small advantage. The December comparison uses concurrent neighbouring stations, so its interpretation is a simultaneous reconstruction. Do not extrapolate the scores to a forecast made before those stations reported.

The separate [WRF comparison](data/cooling.json) pairs the first-layer error with modelled surface heat exchange and boundary-layer depth. It uses the [same two fields](../../../Continuous/) as the tracer experiment. Modelled cooling is another diagnostic, not independent evidence about the local temperature profile. In particular, negative upward sensible heat flux occurs in many hours with wind. To distinguish cold pooling from instrument or exposure effects, use wind and temperature at several heights along one slope as well as a co-located low-speed reference.

## Reproduce

Use the [thermometer archive preparation](../../Valley_Weather/) and the [time-aligned wind series](../). Reuse the same atmospheric cache and earlier model working paths. Run the first command for the observation study and the second for the subset linked to the six-day calculations.

```sh
python scripts/thermal_check.py "$project" "$cache" "$temperatures"
python scripts/cooling.py "$project" "$cache" "$temperatures" "$stage" "$NATIVE" "$work"
```

Sources include ARPAL OMIRL via the regional archive, [ARPAL via OPAS](https://opas.isprambiente.it/str_dataview_station/1043), and [WRF variables](https://github.com/wrf-model/WRF/blob/v4.3/Registry/Registry.EM_COMMON#L1811-L1819). The physical interpretation is motivated by [COLPEX](https://doi.org/10.1002/qj.2159) and the [Seefeld field study](https://doi.org/10.1002/qj.4644). The publications concern other valleys.
