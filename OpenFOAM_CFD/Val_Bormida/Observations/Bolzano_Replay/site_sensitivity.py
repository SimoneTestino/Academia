"""Check site weighting and single-site influence in the archived BTEX rank comparison."""

import argparse
import csv
import hashlib
import io
import json
from collections import Counter, defaultdict
from datetime import datetime
from itertools import groupby
from math import fsum, isclose, sqrt
from pathlib import Path
from zipfile import ZipFile


def midranks(values, weights):
    ordered = sorted(range(len(values)), key=values.__getitem__)
    below = 0.0
    result = [0.0] * len(values)
    for value, tied in groupby(ordered, key=values.__getitem__):
        indices = list(tied)
        mass = fsum(weights[i] for i in indices)
        for i in indices:
            result[i] = below + mass / 2
        below += mass
    return result


def correlation(x, y, weights):
    mass = fsum(weights)

    def centre(values):
        ranked = midranks(values, weights)
        mean = fsum(v * w for v, w in zip(ranked, weights)) / mass
        return [v - mean for v in ranked]

    a, b = centre(x), centre(y)

    def product(u, v):
        return fsum(w * s * t for w, s, t in zip(weights, u, v))

    denom = sqrt(product(a, a) * product(b, b))
    if denom == 0:
        raise ValueError("Observations or predictions are constant within this subset")
    return product(a, b) / denom


def measures(rows, equal_sites):
    counts = Counter(r["station"] for r in rows)
    weights = [(1 / counts[r["station"]] if equal_sites else 1) for r in rows]
    # Ordered pairs keep all non-detections tied below detections without imputing a concentration.
    observations = [
        (
            r["observed_pptv"] != "",
            float(r["observed_pptv"]) if r["observed_pptv"] else 0.0,
        )
        for r in rows
    ]
    footprint = correlation(
        observations, [float(r["score_per_m2"]) for r in rows], weights
    )
    distance = correlation(
        observations, [-float(r["horizontal_distance_m"]) for r in rows], weights
    )
    return dict(footprint=footprint, distance=distance, delta=footprint - distance)


def score(rows):
    return dict(
        windows=len(rows),
        sites=len({r["station"] for r in rows}),
        per_window=measures(rows, False),
        equal_site=measures(rows, True),
    )


def investigate(rows):
    result = score(rows)
    result["site_counts"] = dict(sorted(Counter(r["station"] for r in rows).items()))
    result["censored"] = sum(r["observed_pptv"] == "" for r in rows)
    result["leave_one_site_out"] = [
        dict(omitted_site=s, **score([r for r in rows if r["station"] != s]))
        for s in result["site_counts"]
    ]
    return result


def read_inputs(archive, replay_dir):
    replay = json.loads((replay_dir / "observational-replay.json").read_text())
    with archive.open("rb") as raw:
        assert (
            hashlib.file_digest(raw, "sha256").hexdigest()
            == replay["archive_sha256"]["series.zip"]
        )
    with ZipFile(archive) as source:
        raw = (
            source.read("datasets/BTEX_SF6.tab").decode("utf-8-sig").split("*/\n", 1)[1]
        )
    fields = list(csv.DictReader(io.StringIO(raw), delimiter="\t"))
    pairs_file = replay_dir / "paired-windows.csv"
    with pairs_file.open(newline="") as handle:
        pairs = list(csv.DictReader(handle))
    official = {
        (
            r["Sample ID"],
            r["Date/Time (sampling start)"],
            int(r["Obs duration [min] (of sampling)"]),
        ): r
        for r in fields
    }
    places = defaultdict(set)
    assert len(official) == len(pairs) == 79
    seen = set()
    for r in pairs:
        key = r["station"], r["start"], int(r["duration_min"])
        assert key not in seen
        seen.add(key)
        s = official[key]
        assert (r["observed_pptv"] == "" and s["SF6 [pptv]"] == "") or float(
            r["observed_pptv"]
        ) == float(s["SF6 [pptv]"])
        places[r["station"]].add(
            (s["Latitude"], s["Longitude"], s["Elevation [m a.s.l.]"])
        )
    assert all(len(v) == 1 for v in places.values())
    for phase in ("M", "A"):
        pts = [next(iter(places[s])) for s in places if s.startswith(phase)]
        assert len(set(pts)) == len(pts) == 14
    return replay, pairs, hashlib.sha256(pairs_file.read_bytes()).hexdigest()


def main(archive, replay_dir):
    replay, pairs, paired_digest = read_inputs(archive, replay_dir)
    output = {
        "paired_sha256": paired_digest,
        "dataset": "10.1594/PANGAEA.898757",
        "method": "weighted Pearson correlation of weighted midranks",
        "campaigns": {},
    }
    for phase, name in [("M", "morning"), ("A", "afternoon")]:
        rows = [r for r in pairs if r["phase"] == phase]
        result = investigate(rows)
        for q, col in [
            ("reported_primary", "footprint"),
            ("distance_only_reference", "distance"),
        ]:
            assert isclose(
                result["per_window"][col],
                replay[q][phase]["per_window_spearman"],
                abs_tol=1e-12,
            )
        output["campaigns"][name] = {"full": result}
        if phase == "A":
            disputed = {
                (
                    v["key"][0],
                    v["key"][1],
                    (
                        datetime.fromisoformat(v["key"][2])
                        - datetime.fromisoformat(v["key"][1])
                    ).total_seconds()
                    / 60,
                )
                for v in replay["measurement_reconciliation"]["mismatched_values"]
            }
            clean = [
                r
                for r in rows
                if (r["station"], r["start"], int(r["duration_min"])) not in disputed
            ]
            assert len(clean) == len(rows) - len(disputed) == 48
            output["campaigns"][name]["without_disputed"] = investigate(clean)
    # When all sites have the same weight, repeating all samples at a single site must have no effect.
    m = [r for r in pairs if r["phase"] == "M"]
    s = m[0]["station"]
    duplicated = m + [r for r in m if r["station"] == s]
    assert all(
        isclose(v, measures(duplicated, True)[k], abs_tol=1e-12)
        for k, v in measures(m, True).items()
    )
    (replay_dir / "results.json").write_text(
        json.dumps(output, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="PANGAEA series.zip")
    parser.add_argument("replay_dir", type=Path, help="Output directory from replay.py")
    args = parser.parse_args()
    main(args.archive, args.replay_dir)
