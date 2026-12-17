# Can a three-dimensional reconstruction locate a measured plume?

On 14 February 2017, the Bolzano tracer experiment released 150 kg of SF₆ in the morning and 450 kg in the afternoon from a real stack. We calculated the wind, plume rise and transport on terrain in Bolzano and sampled the result during each field collection. The morning plume is largely missed. **The reconstruction cannot support an absolute air-quality prediction in Val Bormida.**

## Ground observations

Each cell below counts windows where both the measured and the modelled concentration reach 30 parts per trillion by volume, divided by all windows with a quantified measurement. Several windows share a site. Of the 79 tabulated windows, 28 are in the morning, with 14 quantified, and 51 in the afternoon, all quantified. The last two columns give the sum of absolute differences divided by the sum of measurements on the quantified windows only.

| Wind and grid | Morning | Afternoon | Morning error | Afternoon error |
| --- | ---: | ---: | ---: | ---: |
| Interpolated profiles, 250 m | 1/14 | 17/51 | 99.2% | 79.3% |
| Half-hour means held over their intervals, 250 m | 1/14 | 29/51 | 98.5% | 66.6% |
| Same time support, 125 m | 1/14 | 24/51 | 99.0% | 71.2% |
| Same time support, 250 m in the larger basin | 1/14 | 28/51 | 98.5% | 67.2% |

The [design](DESIGN.md) keeps the interpolated run as a control. The [SODAR archive](https://doi.org/10.1594/PANGAEA.898758) labels the end of the averaging period. Holding each mean over that interval preserves its value. This [time support test](TIME_SUPPORT.md) changes twelve afternoon detections. In the 250 m block run no morning window below the analytical limit crossed it in the model. There were no such afternoon windows in the table for testing false alarms. The [sample scores](data/assessment-block-250.json) also use neighbouring cells, the corresponding timestamps in the original files, and five additional samples from those files.

## Why the answer changes

* **Where the tracer went.** At 12:40 CET, before the second pulse, 0.051 kg of the morning release remained in the 14 × 20 km grid. In the [28 × 40 km calculation](BOUNDARY.md) 131.95 kg remained, including 110.25 kg south of the old edge. A separate height breakdown put 116.12 kg above 205 m from local ground. The two partitions overlap. The pressure projection also changes when the domain grows. See the [inventory](data/extended/first-release.json) and the [residual test](RESIDUAL.md).
* **Which wind reached the plume.** During the first release, across 112 matched height and time pairs at the independent Doppler lidar, mean speeds were about 10.3 m/s measured and 1.3 m/s reconstructed. An [audit of the component axes](AXES.md) found a direction offset against the published figure. Applying the previous day's angular offset to a sensitivity run cannot explain a discrepancy in speed. The [axis tests](data/axes_transport.json) use this lidar as an input, so it ceases to be an independent control in those runs.
* **How the plant operated.** Replacing the nominal outlet conditions with [half-hour records](OUTLET.md) while preserving the wind and sample windows left both hit counts unchanged. The [operating point comparison](data/operating-point.json) reports concentration changes as well.
* **Numerical resolution.** Halving the time step preserves the block hit counts. Refining the horizontal grid changes the afternoon count by five. First-order transport, diffusion in steep cells, one thermal profile and a simplified rise law all limit interpretation. Local conservation alone cannot validate a wind profile or a ground concentration.

Each wind field combines an upper-air observation and, where specified, surface observations. The same [finite-volume pressure projection](../../Transport/Coastal_December/Transient/Assimilation/solver/) used in the valley adjusts the fluxes. The [transport solver](solver/) advances a passive scalar every 15 seconds, with a 7.5-second control. Concentrations in the lowest 10 m of the grid approximate measurements near the ground. No measured tracer concentration enters the forcing.

## Reproduction

From this directory, `python3 -B scripts/check.py` audits the compact outputs from 20 experiments, 1,320 ten-minute intervals and three sets of sampling windows. Use Python 3.11 or newer, NumPy, SciPy, pyproj and the [project dependencies](../../scripts/requirements.txt). Native replay also uses rasterio, PyMuPDF and OpenFOAM v2512. The commands below use Bash, a sourced OpenFOAM environment and a fresh work directory outside this checkout.

Follow the [archive instructions](../Bolzano_Replay/) for `series.zip` and `original.zip` from [Falocchi et al., PANGAEA](https://doi.org/10.1594/PANGAEA.898761). Save the [article PDF](https://essd.copernicus.org/articles/12/277/2020/essd-12-277-2020.pdf) in the same directory as `btex-paper.pdf`. Set `ARCHIVES`, `SURFACES` and `WORK` to absolute paths. The surface download is optional if all three verified rasters are already available. Native replay writes intermediate volumes to `WORK`. It checks the stored digests by default. Floating-point results may differ across compilers. Inspect any differences before using `--write` to replace a reference.

```bash
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
project="$(cd ../.. && pwd)"
mkdir -p "$WORK" "$SURFACES"
python3 -B scripts/surfaces.py "$SURFACES" --get
(cd "$project/Transport/Coastal_December/Transient/Assimilation/solver" && wmake)
(cd solver && wmake)
run_basin_stage() {
    local program="$1"
    shift
    python3 -B "scripts/$program.py" "$project" "$ARCHIVES" \
        "$SURFACES/bolzano-grid.tif" "$WORK" "$@"
}
test_pulses() {
    run_basin_stage pulse "$@"
    run_basin_stage sample --reduce "$@"
}
run_basin_stage basin
run_basin_stage flow --kinds surface column block
run_basin_stage lidar --read --replay
python3 -B scripts/axes.py "$ARCHIVES" "$ARCHIVES/btex-paper.pdf"
run_basin_stage flow --kinds literal quarter aligned
test_pulses --tests surface column half_K double_K half_dt alone base \
    block block_half_dt block_alone literal quarter aligned outlet
run_basin_stage basin --dx 125
run_basin_stage flow --dx 125 --kinds surface block
test_pulses --dx 125 --tests surface block
run_basin_stage basin --extend
run_basin_stage flow --extend --kinds surface block
test_pulses --extend --tests surface block alone block_alone
run_basin_stage residual --extend
python3 -B scripts/summarize.py "$ARCHIVES"
python3 -B scripts/axes_transport.py "$ARCHIVES"
python3 -B scripts/outlet.py "$project" "$ARCHIVES"
python3 -B scripts/check.py
```

## Sources and rights

[The BTEX article](https://doi.org/10.5194/essd-12-277-2020), sections 3–5 and figure 7, documents the measurement conditions. The [tracer measurements](https://doi.org/10.1594/PANGAEA.898757), [SODAR](https://doi.org/10.1594/PANGAEA.898758), [lidar](https://doi.org/10.1594/PANGAEA.898755) and [plant measurements](https://doi.org/10.1594/PANGAEA.898756) retain their individual terms. The source archives and figure are excluded. Results here contain calculations and aggregate checks. The tracer record is licensed under CC BY-NC 4.0.

Height inputs combine the [Autonomous Province of Bolzano DTM](https://data.civis.bz.it/it/dataset/modello-digitale-del-terreno-dtm-25m) with [Copernicus GLO-30](https://registry.opendata.aws/copernicus-dem/) in the extension. The [surface reader](scripts/surfaces.py) pins each response. The extended terrain was produced using Copernicus WorldDEM-30 © DLR e.V. 2010-2014 and © Airbus Defence and Space GmbH 2014-2018 provided under COPERNICUS by the European Union and ESA; all rights reserved.
