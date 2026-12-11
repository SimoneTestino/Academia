# Sensitivity to the industrial crosswind at Ferrania

The valley cases use a vertical tracer-flux profile from a heated stack model. How much does that profile change when the speed imposed on the industrial model matches the valley-model wind at the stack mouth? This test changes the inflow speed for two previously selected hours. All three industrial calculations use the same verified coarse mesh of 68,840 cells. [Paired results](data/comparison.json)

| Industrial inflow | Mean tracer-flux height 150 m downstream at iteration 800 | Change in mean from iteration 400 | Valley column change compared with the 3 m/s coarse control |
| --- | ---: | ---: | ---: |
| 3.000 m/s reference | 96.52 m AGL | +0.0012 m | Reference for both hours |
| 1.229 m/s, 5 December at 08:00 UTC | 191.27 m AGL | +18.09 m | 7.06%, numerically unresolved |
| 5.458 m/s, 8 December at 11:00 UTC | 65.83 m AGL | +0.00054 m | 1.46% |

On 8 December the higher crosswind gives a flux-weighted height 30.69 m below the control. The map difference is the sum of absolute changes in the column integrals divided by the control inventory over the entire 30 × 30 km model domain. Individual cells can respond more strongly. At Bragno the unit-source coefficient in the lowest layer changes from 2.950 × 10⁻⁷ to 4.075 × 10⁻⁷ s/m³ (+38.1%). This percentage compares model responses at fixed emission rate. It does not estimate an increase in ambient pollution. [Three station samples](data/stations.json)

On 5 December the heated carrier flow still changes materially at iteration 800. Its largest initial residual is 0.282 and the cellwise RMS wind-vector change from iterations 400 to 800 is 0.628 m/s. At the earlier solution, reverse transport in some vertical bands accounts for 0.049% of the net signed flux. The signed distribution is preserved for diagnosis. Its flux-weighted mean is 173.18 m. The 191.27 m endpoint and the associated receptor coefficients remain numerical diagnostics. This hour also has a large discrepancy between the independent observed and calculated valley wind direction at Dego. [Low-speed calculation](data/profile-5.json) · [Wind check](../../../Climatology/Monthly_Regimes/Neutral_Wind/Station_Check/Low_Wind_Audit/data/december-native-comparison.json)

The controls separate the wind-speed effect from the change in industrial mesh. At 3 m/s the coarse-grid mean is 1.93 m below the published finer-grid mean. Holding 3 m/s fixed changes the valley columns by 0.193% on 5 December and 0.090% on 8 December relative to the finer-grid inventory. The difference between resolutions was tested only at the reference speed. [Coarse reference](data/profile-reference.json) · [Original thermal profile](../data/stack-transfer.json)

## Physical and numerical assumptions

The local inlet speeds come from the frozen Ferrania valley solutions at 60 m AGL. Each sensitivity case uses a uniform industrial inflow in the same orientation relative to the two halls. A fixed turbulence intensity of 7% and length scale of 5 m give $k=1.5(0.07U)^2$ and $\epsilon=0.09^{3/4}k^{3/2}/5$. Both the initial ambient fields and the inlet/backflow values use those quantities. The jet keeps its reference velocity, temperature, diameter and turbulence conditions. The hydrostatic initial pressure, mesh, numerical settings and initial stack geometry come from the same coarse reference run. [Heated stack geometry and inputs](../../../Thermal/Industrial_Crosswind/)

Each carrier run starts from iteration zero. Separate conservative tracer solves sample the carrier states at iterations 400 and 800 through the 1,148 internal faces on the 150 m plane. The nonnegative profile from iteration 800 supplies the corresponding valley run. The weak-wind endpoint is retained solely to quantify its numerical sensitivity. The two coarse control valley runs use the 3 m/s profile under exactly the same valley winds and injection orientation as their episode-specific counterparts. A representative plant layout and independent measurements of the plume under these atmospheric conditions remain unavailable.

## Reproduce

Start in this folder with the same OpenCFD v2512 and Python environment as the [December terrain case](../). Build the [coarse industrial reference](../../../Thermal/Industrial_Crosswind/#calculation-and-reproducibility) and the two Mazzucca-forced valley winds using the parent instructions. The replay needs the completed coarse run, including `log.checkMesh`, `geometry.json`, initial states and saved iterations 400 and 800.

```bash
project=$(cd ../../.. && pwd)
audit="$project/Climatology/Monthly_Regimes/Neutral_Wind/Station_Check/Low_Wind_Audit"
bash scripts/replay.sh "$coarse_reference" "$december_wind_root" \
    "$audit/data/december-native-comparison.json" "$new_work_dir"
```

The last argument must name a new working directory. The script runs the two new carrier cases, extracts all six tracer profiles, solves the four valley footprints, and writes the comparison and station coefficients. It runs one solver at a time. To check the aggregate numbers without rebuilding OpenFOAM fields, run `python3 scripts/compare.py data ../data /tmp/ferrania-crosswind.json` and compare the resulting file to [comparison.json](data/comparison.json).

## Blender volumes for the 8 December comparison

After the replay, export the two Ferrania fields from its working directory. From this folder, run

```bash
for case_name in 8-matched 8-reference; do
    blender --factory-startup --disable-autoexec -b --python-exit-code 1 \
        -P ../scripts/vdb_export.py -- "$new_work_dir" "$case_name" "$new_work_dir/vdb"
done
```

Both volumes share the [parent case coordinate system and units](../#blender-and-openvdb). The exporter verifies the native field hash, checks the inventory and reads the physical voxels back from disk. In Blender 5.2.1 the relative inventory changes were 2.98 × 10⁻¹⁰ for the speed-matched case and 1.06 × 10⁻¹⁰ for the 3 m/s reference.
