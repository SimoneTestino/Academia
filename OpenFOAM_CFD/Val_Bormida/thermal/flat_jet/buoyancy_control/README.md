# Isolating thermal buoyancy

The paired fine-grid cases have identical wind, inlet temperature and vertical momentum. Only thermal feedback in the Boussinesq buoyancy term changes. Two additional coarse calculations check sensitivity to mesh and ceiling height. The diagnostic uses a temperature-excess-weighted centroid over the entire cross-section. It is not a plume edge.

Set `FOAM_BASHRC` to the OpenCFD v2512 installation and execute `./reproduce.sh`. The [generator](../case.py) writes fresh case dictionaries. Use the [field and flux audit](../export.py) to regenerate the [numerical reference](../checks.json). The [technical notes](../README.md) give the coordinates, averaging rules, limitations and software requirements.
