# Val Bormida workspace map

Reviewed on 17 December 2026 against the public project tree. This map covers the published research backend. The [working guide](AI_GUIDE.md) describes how to update it. Recheck this map when a case moves or its inputs change.

| Starting question | First read | Follow the calculation |
| --- | --- | --- |
| Is the drop in recorded calms specific to Dego? | [Matched calendars at 19 sites](../../Transport/Coastal_December/Transient/Assimilation/Instrument_History/) | [Comparison at equal maxima](../../Transport/Coastal_December/Transient/Assimilation/Instrument_History/MAXIMA.md) |
| Does local information improve the wind farther away? | [Withheld instruments](../../Transport/Coastal_December/Transient/Assimilation/) | [Pressure response](../../Transport/Coastal_December/Transient/Assimilation/Post_Projection/) and [terrain exposure](../../Transport/Coastal_December/Transient/Assimilation/Exposure/) |
| Does refining the terrain reduce the error? | [Four local grids](../../Transport/Coastal_December/Transient/Nested/) | [Matched tracer tests](../../Transport/Coastal_December/Transient/Nested/data/tracer-scores.json) |
| How do time-varying winds reach the tracer equation? | [Hourly projections and transfer](../../Transport/Coastal_December/Transient/) | [Independent budget audit](../../Transport/Coastal_December/Transient/scripts/check.py) |
| Can a tracer percentage be interpreted as a health effect? | [Mass comparison](../../Transport/Coastal_December/Transient/Nitrogen/) | [Background, guidance and limitations](../../Observations/Cairo_Stations/Annual_Context/) |
| What did the instruments record? | [Cairo monitoring stations](../../Observations/Cairo_Stations/) | [Frozen data and provenance](../../data/) |
| How are terrain and valley winds reconstructed? | [Terrain inputs](../../Geography/) | [Monthly wind cases](../../Climatology/Monthly_Regimes/Neutral_Wind/) and [station checks](../../Climatology/Monthly_Regimes/Neutral_Wind/Station_Check/) |
| How does skill change with season or site? | [Twelve calendar blocks, 19 stations](../../Transport/Coastal_December/WRF/Verification/ICON/) | [Five later days and the Piedmont network](../../Transport/Coastal_December/WRF/Verification/) |
| How can a reader check the public examples? | [Airborne particles and annual benchmarks](../../Observations/Cairo_Stations/Annual_Context/) | [Concurrent wind and benzene](../../Observations/Cairo_Stations/Wind_Pairing/) and [traffic equivalents](../../Observations/Stack_Scenarios/Traffic/) |
| Why do the wind models miss calms at Dego? | [Low-wind observations and overnight comparison](../../Climatology/Monthly_Regimes/Neutral_Wind/Station_Check/Low_Wind_Audit/) | [Monthly counts, temporal support and source hashes](../../Climatology/Monthly_Regimes/Neutral_Wind/Station_Check/Low_Wind_Audit/data/) |
| What assumptions describe the stack? | [Stack scenarios](../../Observations/Stack_Scenarios/) | [3-D heated crosswind case and two-grid check](../../Thermal/Industrial_Crosswind/) |
| How is the heated reference coupled to the December valley winds? | [Reference and terrain cases](../../Transport/December_Valley/) | [Station samples, native mass balance and sensitivities](../../Transport/December_Valley/data/) |
| Which anemometers are independent of the regional reconstruction? | [Sampling, coordinates and flags](../../Transport/Coastal_December/WRF/Network/) | [Four-day surface diagnostics](../../Transport/Coastal_December/WRF/) and [held-out 3-D fields](../../Transport/Coastal_December/Conditioning/) |
| What happens after two days of continuous emissions? | [Six days over the full coastal domain](../../Transport/Coastal_December/Transient/Continuous/) | [Same hours at three stations](../../Transport/Coastal_December/Transient/Continuous/MATCHED.md) |
| Can we anticipate calms at Mazzucca? | [Prior-hour and persistence tests](../../Transport/Coastal_December/Transient/Assimilation/Local_History/) | [Night cooling and observed temperature differences](../../Transport/Coastal_December/Transient/Assimilation/Local_History/Stratification/) |
| What changes when the domain reaches the sea and covers both 50 km circles? | [Paired station-driven RANS and WRF transport](../../Transport/Coastal_December/) | [Native scalar volumes, radial inventories and wind checks](../../Transport/Coastal_December/data/) |
| How does transport change with the site? | [Terrain tracer](../../Transport/Terrain_Tracer/) | [Vertical profiles](../../Transport/Vertical_Profiles/) and [near-field simulations](../../Transport/Stack_Crosswind/) |
| How closely do simulated plumes match the Bolzano releases? | [Twenty 3-D comparisons](../../Observations/Bolzano_Transport/) | [Lidar and wind directions](../../Observations/Bolzano_Transport/AXES.md) and [sampling windows](../../Observations/Bolzano_Sampling_Windows/) |
| How do I reproduce a published value or figure? | [Baseline commands](../../scripts/) | [Report inputs and rendering](../../Publications/) |

The [project README](../../README.md) is the human entry point. Local case READMEs govern numerical settings and explain checks and remaining uncertainties. The input manifest and provider records govern provenance. Consult the data licences before redistributing source material.

GitHub contains the public code and selected data. The local research workspace also holds full solver runs and working material. The website publishes reader editions separately. File presence on one surface does not establish publication or validation on another. Older editions can be inspected at their cited Git revisions.
