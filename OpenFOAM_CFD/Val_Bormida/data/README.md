# Wind baseline data

| Path | Contents and use |
| --- | --- |
| [raw_data](raw_data/) | Frozen public wind observations. File 1043 contains the OPAS series for Mazzucca. The three wind files preserve Arpa Piemonte station identifiers and provider time labels. |
| [processed_data](processed_data/) | Projected terrain grid, station registry and [baseline results](processed_data/Baseline/) used for offline comparisons. |
| [manifest.json](manifest.json) | Source requests, processing notes and SHA-256 digests of the frozen input files. |
| [catalogue.sql](catalogue.sql) | SQLite schema for providers, stations, observations and coverage. The [catalogue command](../scripts/README.md) populates it from the frozen files. |

See the [data licences](../DATA-LICENCES.md) for attribution and redistribution terms. Additional datasets specific to a model are documented with that case.
