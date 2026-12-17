# Atmospheric dispersion in Val Bormida

How would a hypothetical stack at Ferrania or Cengio affect what the air-quality stations in Cairo Montenotte measure? This repository contains the terrain reconstruction, wind observations, OpenFOAM cases and tracer calculations behind the [technical handbook](https://colivingliguria.pages.dev/library/environment/incinerator/handbook?lang=en). Explore the [interactive station comparison](https://colivingliguria.pages.dev/library/environment/incinerator/quality?lang=en#terrain-scenarios) to see how the results depend on the assumed site and wind regime.

The wind can reverse which of the two sources gives the larger tracer response at Bragno. The station is nearer to Ferrania, yet Cengio produces the larger response there on 5 December. The comparison reverses on 8 December. Matching local winds remains difficult. A reconstruction using the preceding hour identifies only one of 26 calms at Dego over four observation periods. Treat the results as conditional transport tests. The study cannot establish a future annual concentration or a health effect.

| To investigate | Start here |
| --- | --- |
| Can a station be reproduced without its current reading? | [576 hours at three stations](Transport/Coastal_December/Transient/Assimilation/) · [288 further hours](Transport/Coastal_December/Transient/Assimilation/Post_Projection/) · [43 terrain surveys](Transport/Coastal_December/Transient/Assimilation/Exposure/) |
| Does the nearer site always give the higher response? | [Changing winds over twelve hours](Transport/Coastal_December/Transient/) · [Cell size and sampling](Transport/Coastal_December/Transient/TERRAIN_TEST.md) |
| What does 1.27% mean at Bragno? | [Measured NOₓ and simulated tracer](Transport/Coastal_December/Transient/Nitrogen/) |
| Can this approach find a real plume? | [Bolzano, two measured releases](Observations/Bolzano_Transport/) · [Effect of extending the terrain](Observations/Bolzano_Transport/BOUNDARY.md) |
| When were local benzene concentrations higher? | [Paired hours at Cairo](Observations/Cairo_Stations/Wind_Pairing/) · [Annual background and health guidance](Observations/Cairo_Stations/Annual_Context/) |
| How many car journeys would emit the same mass? | [Published annual stacks, vehicle factors and conversion](Observations/Stack_Scenarios/Traffic/) |
| Regional terrain, river geometry and elevation sources | [Geography](Geography/) |
| Where did recorded calm hours become less frequent? | [Five matched calendars and three summers of hourly maxima](Transport/Coastal_December/Transient/Assimilation/Instrument_History/) |
| Does an annual average hide wind errors? | [Twelve months, nineteen instruments](Transport/Coastal_December/WRF/Verification/ICON/) · [Five later days and a cross-border comparison](Transport/Coastal_December/WRF/Verification/) |
| How accurate are the winds used for the regional tracer calculations? | [Network observations](Transport/Coastal_December/WRF/Network/) · [Four-day comparison](Transport/Coastal_December/WRF/) · [3-D tests and tracer fields](Transport/Coastal_December/Conditioning/) |
| Wind regimes, inlet conditions and comparison with anemometers | [Climatology](Climatology/) |
| Air-quality measurements and independent tracer experiments | [Observations](Observations/) |
| Heated releases and the reference industrial stack | [Thermal cases](Thermal/) |
| Crosswind dispersion and the two siting scenarios | [Transport](Transport/) |
| The numerical inputs behind a published figure | [Publications](Publications/) |
| Frozen station records, terrain inputs and the SQLite schema | [Data catalogue](data/) |
| Run the offline check or reproduce the baseline solves | [Baseline commands](scripts/) |

Simone Testino defined the research questions and reviewed the terrain geometry. The work was undertaken independently, with AI assistance. The [code licence](LICENCE-CODE) and [data licences and attribution](DATA-LICENCES.md) cover different parts of the repository.

For maintainers, read the [working guide](.system/ai/AI_GUIDE.md) and the [Cicerone workspace map](.system/ai/CICERONE.md).
