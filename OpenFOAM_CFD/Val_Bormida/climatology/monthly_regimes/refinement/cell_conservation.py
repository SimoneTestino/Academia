"""Reconstruct local volume flux conservation from every internal and boundary face."""
from pathlib import Path
import json
import re

import numpy as np

ROOT = Path(__file__).resolve().parent
LIST = re.compile(r"\n(\d+)\s*\(([^()]*)\)", re.S)

def labels(path):
    match = LIST.search(path.read_text())
    values = np.fromstring(match[2], sep=" ", dtype=int)
    assert len(values) == int(match[1])
    return values

def face_values(value, count):
    if match := re.search(r"\buniform\s+(\S+);", value):
        return np.full(count, float(match[1]))
    match = LIST.search(value)
    values = np.fromstring(match[2], sep=" ")
    assert len(values) == int(match[1]) == count
    return values

def audit(case):
    poly = case / "constant/polyMesh"
    owner, neighbour = [labels(poly / name) for name in ("owner", "neighbour")]
    boundary = re.findall(r"(\w+)\s*\{[^}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);", (poly / "boundary").read_text(), re.S)
    step = max(int(p.name) for p in case.iterdir() if p.name.isdigit())
    inside, outside = (case / str(step) / "phi").read_text().split("boundaryField", 1)
    flux = np.full(len(owner), np.nan)
    flux[:len(neighbour)] = face_values(inside.split("internalField", 1)[1], len(neighbour))
    for patch, count, start in boundary:
        body = re.search(r"\b" + patch + r"\s*\{([^}]+)\}", outside)[1]
        flux[int(start):int(start)+int(count)] = face_values(body.split("value", 1)[1], int(count))
    assert np.isfinite(flux).all()
    cell_count = int(owner.max()) + 1
    def sums(idx, values):
        return np.bincount(idx, weights=values, minlength=cell_count)
    imbalance = sums(owner, flux) - sums(neighbour, flux[:len(neighbour)])
    through = (sums(owner, abs(flux)) + sums(neighbour, abs(flux[:len(neighbour)])))/2
    assert np.all(through > 0)
    local = abs(imbalance)/through
    return dict(saved_iteration=step, cells=cell_count, faces=len(flux),
                relative_p50=float(np.median(local)), relative_p95=float(np.percentile(local,95)),
                relative_max=float(local.max()), sum_abs_imbalance_over_total_throughput=float(abs(imbalance).sum()/through.sum()))
if __name__ == "__main__":
    cases=json.loads((ROOT/"derived/wind-checks.json").read_text())["cases"]
    checks={k:audit(ROOT/"runs"/k) for k in cases}
    result=dict(definition="abs(sum outward signed face phi)/(0.5 sum abs face phi) per cell, native saved ASCII fields",cases=checks)
    (ROOT/"derived/cell-conservation.json").write_text(json.dumps(result,indent=2)+"\n")
    print(checks)
