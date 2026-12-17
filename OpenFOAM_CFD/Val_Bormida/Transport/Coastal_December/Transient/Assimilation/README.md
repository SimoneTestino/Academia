# Can you reconstruct a sheltered station without reading its anemometer?

[Changing winds and transport](../) · [Observation network](../../WRF/Verification/) · [Terrain survey](Exposure/) · [Pressure-aware transfer](Post_Projection/) · [Local thermometers and calm hours](Valley_Weather/)

A better estimate at a station can coincide with very little improvement a few kilometres away. Our strongest test of this distinction withholds the current readings at Dego–Girini, Colle di Cadibona and Savona–Istituto Nautico together. It covers every hour of 5–7 February, May and August and 1–15 December 2026 in UTC. Those 24 days overrepresent December. The weather service that produced the upstream analysis may itself use observations.

## Which information made the difference?

The [19-station record check](Instrument_History/) shows how often low speeds appear at Dego in different years, including a separate comparison at equal hourly maxima. This matters when comparing model performance over time.

Each row below covers 576 hours. The last row uses the sums over all three stations. The metric is 100 × the sum of absolute speed errors divided by the sum of observed speeds. Every observation including zero contributes. Compare the [complete scores](data/performance.json), [design](DESIGN.md) and [time splits](data/prior.json).

| Station | P | S | H | L | Individual hours within ±20% under L | Calms found / observed | False calm alarms |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Dego | 38.4% | 38.4% | 30.2% | 26.3% | 281 / 555 | 1 / 26 | 6 |
| Cadibona | 48.4% | 48.4% | 21.7% | 18.2% | 327 / 576 | 0 / 0 | 0 |
| Savona | 29.1% | 29.1% | 19.6% | 15.0% | 408 / 576 | 0 / 1 | 2 |
| Pooled | 40.8% | 40.8% | 22.5% | 18.6% | 1,016 / 1,707 | 1 / 27 | 8 |

* **P** starts with ICON‑2I, the 10 m wind and five pressure levels. Reconstruct the column above the terrain and project the field onto conservative face fluxes in OpenFOAM.
* **S** adds concurrent vectors at other instruments, excluding the three targets and a 1 km guard. The fixed correction decays over horizontal distance, differences in terrain height and height above the ground. Its horizontal scale is 4 km. These settings prevent a single valley reading from controlling a distant pass.
* **H** adds three local estimates fitted against earlier observations at the three target stations. Each training interval ends before its test month begins. **L** can also use the observed local wind one hour earlier. They reconstruct historical conditions at known instruments. They require information a stand-alone forecast at a new site would lack.

The ±20% count uses positive observed speeds only. Calm means less than 0.5 m/s. A missing direction does not become a zero wind. Direction errors use a shared resolved subset. The model samples the lowest layer near 10 m at each horizontal coordinate. Sensor height and exposure remain uncertain where the register omits them.

At Dego the mean signed speed error under L is −0.20 m/s. The absolute error is 0.44 m/s. A small signed error can hide missed calms. The 20% study target fails at Dego. The [additional 12-day replay](Post_Projection/) also asks whether reversing the order of the station constraint and the pressure correction helps.

## Does this transfer to places without local training?

The [spatial experiment](GEOGRAPHY.md) withholds each of 19 Ligurian instruments in turn and tests two further networks with separate clocks. The [results](data/geography.json) report hourly matches, unavailable observations, height checks, directions, timing sensitivity and the individual stations.

| Independent comparison within the local workflow | Paired records | Speed error |
| --- | ---: | ---: |
| Liguria, P → S with the additional station withheld | 10,376 | 44.26% → 44.31% |
| Piedmont, unprojected → projected, on-the-hour records at qualified instruments | 1,016 | 56.27% → 55.16% |

A separate [5 m terrain test](Exposure/) probes whether exposure explains the gap. None of these station scores measures an error in air pollution.

## How much changes in a tracer run?

The [transfer protocol](TRANSFER.md) keeps the source, turbulent diffusivity, sampling and initial condition fixed. For each of 5 and 8 December, reproduce the four wind fields by direct projection. The transport code takes those exact hourly face fluxes. The P control matches the previously published `icon_levels_tag` runs. The [direct projections](data/direct.json), [neighbourhood calculations](data/transport-reductions.json) and [transport results](data/transport.json) include both sources and a time-step check.

For Ferrania on 8 December, the 12 h Bragno cell mean changes from 0.257 under P to 0.243 under L, in µg/m³ for a continuous 1 g/s passive source. Halving the time step under L gives 0.243 again at that precision. The correction depends strongly on distance from an instrument. There is no measured plant signal against which these concentrations could be calibrated.

## Verify the published results

The [twenty run records](data/runs/) include four independent repeats of the unadjusted ICON control, labelled `panelP`. These records intentionally match the parent transport results except for the run, variant and wind labels. This makes it possible to verify the reductions against a completed working directory with `python scripts/transport.py "$project" --stage "$stage"`, without running the four controls again. Keep `--stage` off when checking the summaries alone.

Use a clean Python environment with NumPy and SciPy. Run in this directory.

```bash
project=$(cd ../../../.. && pwd)
python scripts/check.py
python scripts/transport.py "$project"
```

The first command checks 179 score records, recomputes 24 h × three stations × four fields from the direct solver output and verifies the budgets and fixed-support contrasts. The four P histories are read from [the parent runs](../data/runs/) to avoid duplicate copies.

## Rebuild with the source archives

Use a disposable checkout, with OpenFOAM v2512 and the prerequisites of the [regional replay](../) and [annual wind reconstruction](../../WRF/Verification/ICON/). Set `NATIVE` and `CONDITIONED` to the two solver work areas described there, `ICON` to the directory containing the frozen weather caches and `PIE` to the archived Piedmont observations for 10–15 December GMT. Replace no archived measurements with a rolling web response. Install LightGBM 4.6.0 and set `stage` to an empty absolute working directory. Several stages write compact results back into this checkout. Information needed to check the proprietary or rolling snapshots is retained separately from the gridded forcing.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p "$stage" "$stage/series" "$stage/runs" data/runs
(cd solver && wmake)
export PATH="$FOAM_USER_APPBIN:$PATH"
python scripts/panel.py "$project" "$ICON"
python scripts/prior.py "$project" "$ICON" "$stage"
python scripts/reconstruct.py "$project" "$ICON" "$stage" "$NATIVE" --episodes
python scripts/projection_panel.py "$project" "$ICON" "$stage" "$NATIVE" --basis
python scripts/projection_panel.py "$project" "$ICON" "$stage" "$NATIVE"
python scripts/score.py "$project" "$stage"
python scripts/geographical.py "$project" "$ICON" "$stage" "$NATIVE" --liguria --piedmont
python scripts/geographical.py "$project" "$ICON" "$stage" "$NATIVE" --score --pie "$PIE"
python scripts/reconstruct.py "$project" "$ICON" "$stage" "$NATIVE" --episodes --transport "$stage/series"
for variant in panelP_tag panelS_tag panelH_tag panelL_tag
do
  python ../scripts/advance.py "$project" "$NATIVE" "$CONDITIONED" "$stage/series" "$stage/runs" "$PWD/data" --variant "$variant"
done
python ../scripts/advance.py "$project" "$NATIVE" "$CONDITIONED" "$stage/series" "$stage/runs" "$PWD/data" --variant panelL_tag --dt 30
python scripts/transport.py "$project" --stage "$stage"
```

[Pressure-column receipts](data/profiles.json) identify the exact time slices. `scripts/prefetch.py` is an optional cache warmer. The native [solver](solver/terrainPanel.C) uses the regional pressure equation through a binary interface. The full panel combines projected perturbations about a fixed base flow. It checks divergence and boundary balance, then compares this linear calculation with 96 independent native projections on the 24 transport hours. See [basis](data/projected-basis.json), [agreement](data/replication.json) and [input and output references](data/checksums.json). Reproducible calculations can still miss the measured wind.
