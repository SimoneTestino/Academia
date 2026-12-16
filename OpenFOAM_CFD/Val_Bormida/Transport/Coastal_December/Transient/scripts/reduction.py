"""Reduce whole registered cases in batches without retaining every scratch grid.

Never substitutes for the native solves. Batches retain the SHA-256 chain back
to solver records and to the plane and column arrays used during reduction.
"""

import json
import argparse
import hashlib
from pathlib import Path
from account import REF, SITES, CENTRES, assemble, summarise, compact
from receptor_network import summarise as receptors
from contrasts import contrasts

CYCLE = [(v, 60) for v in REF] + [("tag", 30), ("stationary_tag", 30)]
KEYS = sorted(f"{d}-{s}-{v}-{n}" for v, n in CYCLE for s in SITES for d in CENTRES)


def load(p):
    return json.loads(Path(p).read_bytes())


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def require(test, reason):
    if not test:
        raise ValueError(reason)


def put(p, d, indent=None):
    raw = (
        json.dumps(
            d,
            ensure_ascii=False,
            allow_nan=False,
            indent=indent,
            separators=(",", ":") if not indent else None,
        )
        + "\n"
    )
    buf = p.with_suffix(".pending")
    buf.write_text(raw)
    require(load(buf) == d, "Non-canonical records")
    buf.replace(p)


def reduce(data, project, work, dest, variants):
    selected = set(variants) | {"tag"}
    require(not selected - set(REF), "Unknown family")
    combos = [
        (v, n)
        for v, n in CYCLE
        if v in selected and (n == 60 or "stationary_tag" in selected)
    ]
    names = [f"{d}-{s}-{v}-{n}" for v, n in combos for d in CENTRES for s in SITES]
    check = assemble(data, work, False, True, select=names)
    sites = load(data / "stations.json")
    rows = receptors(project, sites, data, work, sorted(selected - {"regional"}))
    records = {}
    for name in sorted(names):
        source = data / "runs" / (name + ".json")
        case = load(source)
        proof = dict(run=sha(source), columns={}, samples={})
        for h in case["hours"]:
            k = h["utc"][8:13].replace("T", "-")
            array = work / name / (k + ".npz")
            proof["columns"][k] = sha(array)
            require(proof["columns"][k] == h["output_sha256"], "Column identity lost")
            if name in rows["cases"]:
                samples = work / name / (k + ".surface.npz")
                proof["samples"][k] = sha(samples)
        require(len(proof["columns"]) == 12, "Expected 12 complete hours")
        records[name] = proof
    item = dict(
        accounts=check,
        surface=rows,
        proof=records,
        stations=sha(data / "stations.json"),
    )
    if dest.exists():
        require(load(dest) == item, "Repeated reduction changed")
    else:
        put(dest, item)
    print(
        "Verified", len(check["cases"]), "runs and", len(rows["cases"]), "ground series"
    )


def merge(data, parts, write):
    packages = [load(f) for f in parts]
    result = {}
    for kind, keys in (("accounts", ["cases"]), ("surface", ["cases", "paired"])):

        def metadata(r):
            return {k: v for k, v in r[kind].items() if k not in keys}

        section = metadata(packages[0])
        require(
            all(metadata(x) == section for x in packages), "Incompatible definitions"
        )
        for key in keys:
            valid = {}
            for part in packages:
                for k, v in part[kind][key].items():
                    require(k not in valid or valid[k] == v, "Shared reference differs")
                    valid[k] = v
            section[key] = dict(sorted(valid.items()))
        result[kind] = section
    require(
        all(x["stations"] == sha(data / "stations.json") for x in packages),
        "Registry changed",
    )
    full = result["accounts"]
    require(
        sorted(full["cases"]) == KEYS,
        "Incomplete cross of sites, dates, methods and steps",
    )
    require(
        sorted(result["surface"]["cases"])
        == [k for k in KEYS if k.endswith("-60") and "regional" not in k],
        "Incomplete receptor series",
    )
    for k, item in full["cases"].items():
        source = data / "runs" / (k + ".json")
        for x in packages:
            if k in x["accounts"]["cases"]:
                require(x["proof"][k]["run"] == sha(source), "Solver record changed")
        subset = compact(summarise(load(source)))
        require(
            all(item[x] == y for x, y in subset.items()), "Numerical summary differs"
        )
    for key, item, indent in [
        ("accounts", full, None),
        ("surface-response", result["surface"], None),
        ("contrasts", contrasts(full), 2),
    ]:
        path = data / (key + ".json")
        if write:
            put(path, item, indent)
        require(load(path) == item, "Changed output " + key)
    print(
        "Verified",
        len(KEYS),
        "solves and",
        len(result["surface"]["cases"]),
        "station series",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("--batch", nargs=3, type=Path, metavar=("PROJECT", "WORK", "DEST"))
    p.add_argument("--variants", nargs="+", default=REF)
    p.add_argument("--merge", nargs="+", type=Path)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    require(bool(a.batch) != bool(a.merge), "Choose batch or merge")
    if a.batch:
        reduce(a.data, *a.batch, a.variants)
    else:
        merge(a.data, a.merge, a.write)
