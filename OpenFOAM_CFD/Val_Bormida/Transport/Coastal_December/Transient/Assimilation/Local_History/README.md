# The previous hour at Mazzucca

This experiment uses the preceding hour at Mazzucca. It is a test at a known instrument. In the [six-day transport analysis](../../Continuous/) the same instrument was held out entirely. Neither the published hourly face fluxes nor the simulated plume were replaced by this diagnostic.

## A benchmark that is hard to beat

The [protocol](PROTOCOL.md) was fixed before retrieving the later OPAS snapshot and computing this update. November 5–7 and December 1–15 supply 431 matched hours, including 125 measured calms below 0.5 m/s. The last measurement corresponds to 15 December at 22 UTC under the assumed CET starting label.

| Information at Mazzucca | Normalised absolute speed error | Calms detected | False alarms |
| --- | ---: | ---: | ---: |
| No local input, parent ICON field L | 50.66% | 11 | 9 |
| Two hours earlier | 34.14% | 100 | 26 |
| Previous speed along the current model direction | 24.45% | 97 | 13 |
| Previous measured vector, with calm treated as unresolved | 23.55% | 108 | 18 |
| Repeat the last speed, without a 3D calculation | 23.50% | 109 | 16 |

The update catches just **3 of 16 onsets** and still indicates calm on **12 of 16 recoveries**. The hourly forecast most often improves while the same regime persists. Its speed error is essentially the same as the result from simply repeating the preceding observation. The [transition counts](data/comparison.json) are therefore central to the conclusion.

## Computation

Use the [pressure-projected response operator](../Post_Projection/), maintaining its length scales and observation weights. Two additional unit perturbations define the response to the two horizontal components at the fourth mast. Reconstruct the response using the prior observation and compare five representative intervals against direct OpenFOAM projections. The [verification record](data/validation.json) includes the propagation of residuals and the distinction between the speeds near the instrument and at the two 60 m stack locations. The wider history is a linear reconstruction of the pressure response. It does not contain 431 independent thermodynamic integrations.

The recorded OPAS stream is first-level data from [ARPAL through ISPRA, station 1043](https://opas.isprambiente.it/str_dataview_station/1043), IODL 2.0. All 672 overlapping records of the 17 December capture agree with the previously published [paired-station data](../../../../../Observations/Cairo_Stations/Wind_Pairing/). The [48 further records](data/new-hours.json) include both the source hash and the first label used. We preserve the earlier record, including unavailable values at its end.

## Reproduce

After [the parent atmospheric experiment](../) and [the additional controls](../Post_Projection/) set `project` to the Val_Bormida repository directory, `cache` to the weather cache, `stage` to the parent assimilation working directory and `NATIVE` to the original native solver workspace. This run uses the installed solver for the direct checks. It requires the ICON inputs and earlier pressure projections.

```sh
python scripts/mast.py "$project" "$cache/icon" "$stage/post" "$NATIVE"
```

Add `--build` to reconstruct the [pressure response](data/operator.json) and check it against the retained table. The original source capture is optional via `--snapshot`. The 48 additional records are already included. The [thermometer study](Stratification/) tests a different physical explanation for the missed transitions.
