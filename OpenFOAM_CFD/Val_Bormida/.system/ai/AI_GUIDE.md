# Working guide

Start with the [workspace map](CICERONE.md) and the README for the case you intend to change. Commands in the [baseline guide](../../scripts/README.md) run from the project root. Other cases specify their own working directories and dependencies.

Keep provider identifiers, coordinates, time bases, units and licences with the corresponding data. Preserve frozen observations and verification records. Write fresh captures and solver outputs to a separate destination. If a method or input changes, document which case was rerun and which comparison supports the new result.

Only public research inputs, source code and compact reproducibility products belong here. Check referenced files on a case-sensitive filesystem and run the affected offline checks before publishing a move. Cite a commit-specific path for the exact calculation behind a figure. Use the project or site resource link for readers seeking the current version.
