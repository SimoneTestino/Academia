"""Report where the airborne inventory above the 5 km coastal land strip lies."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from reader_fields import BOUNDS, coastal_fractions


def percentiles(values, weights, quantiles=(0.1, 0.5, 0.9)):
    order = np.argsort(values, kind="stable")
    cumulative = weights[order].cumsum()
    if cumulative[-1] <= 0 or np.any(weights < 0):
        raise ValueError("Invalid coastal tracer weights")
    indexes = np.searchsorted(cumulative, cumulative[-1] * np.asarray(quantiles))
    return values[order[indexes]].tolist()


def profile(results, mask):
    _, land = coastal_fractions(mask)
    yy, xx = np.indices(land.shape)
    x = BOUNDS[0] + (xx + 0.5) * 1000
    y = BOUNDS[1] + (yy + 0.5) * 1000
    shoreline = json.loads((results / "shoreline-check.json").read_text())
    output = {}
    for key, audit in shoreline.items():
        native = json.loads((results / f"{key}.json").read_text())
        sx, sy = native["source_xy_m"]
        radius = np.hypot(x - sx, y - sy) / 1000
        column = np.asarray(native["columns"]).reshape(land.shape)
        weight = land * column
        fraction = weight.sum() / column.sum()
        np.testing.assert_allclose(fraction, audit["shares"]["coast"], rtol=1e-12, atol=1e-16)
        # When only numerical tails reach the coast, avoid presenting a conditional median.
        shape = None
        if fraction >= 0.001:
            shape = percentiles(radius.ravel(), weight.ravel())
        output[key] = dict(coastal_land_fraction=float(fraction), coastal_distance_km_p10_p50_p90=shape,
                           field_sha256=audit["field_sha256"])
    return {
        "definition": ("Straight-line distance from the reference stack to the 1 km cell centre. "
                       "Quantiles are weighted by vertically integrated tracer times the land area "
                       "within 5 km of the sea. They describe the coastal airborne inventory inside "
                       "the domain. Conditional distances are omitted below a 0.1% domain share."),
        "marine_mask_sha256": hashlib.sha256(mask.read_bytes()).hexdigest(),
        "cases": output,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("results", type=Path)
    cli.add_argument("mask", type=Path)
    args = cli.parse_args()
    table = profile(args.results, args.mask)
    (args.results / "coastal-distance.json").write_text(json.dumps(table, indent=2, allow_nan=False) + "\n")
