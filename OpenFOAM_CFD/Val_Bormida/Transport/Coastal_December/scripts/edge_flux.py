"""Locate lateral tracer outflow over land and sea on the four regional boundaries."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import sys

import numpy as np
from PIL import Image


def edge_masks(mask):
    meta = json.loads(mask.with_suffix(".json").read_bytes())
    if meta["sha256"] != hashlib.sha256(mask.read_bytes()).hexdigest():
        raise ValueError("Marine-mask digest mismatch")
    bitmap = np.asarray(Image.open(mask)) > 0
    south_up = bitmap[::-1]
    return {
        k: v.reshape(-1, 25).mean(axis=1)
        for k, v in (
            ("west", south_up[:, 0]),
            ("east", south_up[:, -1]),
            ("south", south_up[0, :]),
            ("north", south_up[-1, :]),
        )
    }


def calculate(work, mask, diagnostics, results):
    sys.path.insert(0, str(diagnostics))
    from diagnostics import field, patches

    sea = edge_masks(mask)
    text = (work / "wind-5/0/C").read_text().split("boundaryField", 1)[1]
    locations = patches(text)
    weights = {}
    for side, water in sea.items():
        block = locations[side]
        vectors = np.array(
            [
                list(map(float, r.split()))
                for r in re.findall(r"\(([^()\s]+\s+[^()\s]+\s+[^()\s]+)\)", block)
            ]
        )
        ix = np.floor(vectors[:, 1 if side in ("west", "east") else 0] / 1000).astype(
            int
        )
        assert (
            ix.min() == 0
            and ix.max() == len(water) - 1
            and len(vectors) == 13 * len(water)
        )
        weights[side] = water[ix]
    table = {}
    for path in sorted(work.glob("tracer-*-*-*")):
        key = path.name.removeprefix("tracer-")
        if not re.fullmatch(r"[58]-(cengio|ferrania)-(wrf|rans)", key):
            continue
        record = results / (key + ".json")
        if not record.is_file():
            continue
        qa = json.loads(record.read_text())["snapshots"][-1]
        end = path / f"{qa['time_label']:g}"
        if hashlib.sha256((end / "T").read_bytes()).hexdigest() != qa["field_sha256"]:
            raise ValueError(f"{key} scalar digest mismatch")
        native = patches((end / "tracerFlux").read_text().split("boundaryField", 1)[1])
        sides = {}
        for side, w in weights.items():
            f = field(native[side], "value", len(w))
            np.testing.assert_allclose(
                f.sum(), qa["net_tracer_flux_per_patch"][side], atol=1e-10
            )
            sides[side] = dict(
                land=float(np.maximum(f, 0) @ (1 - w)),
                sea=float(np.maximum(f, 0) @ w),
                incoming=float(-np.minimum(f, 0).sum()),
            )
        sea_out = sum(s["sea"] for s in sides.values())
        land_out = sum(s["land"] for s in sides.values())
        table[key] = dict(
            lateral_outward_sea_fraction=sea_out / (sea_out + land_out),
            lateral_outward_land_fraction=land_out / (sea_out + land_out),
            positive_lateral_flux=sea_out + land_out,
            top_net=qa["net_tracer_flux_per_patch"]["top"],
            sides=sides,
            field_sha256=qa["field_sha256"],
        )
    return table


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "mask", "diagnostics", "results"):
        p.add_argument(name, type=Path)
    p.add_argument("--all", action="store_true")
    a = p.parse_args()
    table = calculate(a.work, a.mask, a.diagnostics, a.results)
    if a.all and len(table) != 8:
        raise ValueError("Eight final cases are required")
    if a.all:
        (a.results / "edge-flux.json").write_text(json.dumps(table, indent=2) + "\n")
    for k, v in table.items():
        print(k, round(100 * v["lateral_outward_sea_fraction"], 5), v["top_net"])
