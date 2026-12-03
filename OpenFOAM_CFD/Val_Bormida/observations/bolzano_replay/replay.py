"""Reproduce the two BTEX observation windows; frozen-column transport diagnostic."""

import argparse
import csv
import hashlib
import io
import json
import math
from collections import defaultdict
from datetime import datetime
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from pyproj import Transformer
from scipy.stats import spearmanr, rankdata


def table(z, filename, metadata=False):
    text = z.read(filename).decode("utf-8-sig")
    if metadata:
        text = text.split("*/\n", 1)[1]
    return list(csv.DictReader(io.StringIO(text), delimiter="\t"))


def minute(s):
    t = datetime.fromisoformat(s)
    if t.date().isoformat() != "2017-02-14":
        raise ValueError(s)
    return t.hour * 60 + t.minute


def compare_samples(tabulated, original):
    def records(key, lo, hi, method, sf, rows):
        result = {}
        for row in rows:
            if not row[lo]:
                continue
            k = (row[key], row[lo][:16], row[hi][:16], row[method])
            if k in result:
                raise ValueError(("duplicate sample", k))
            result[k] = float(row[sf]) if row[sf].strip() else None
        return result

    a = records(
        "Sample ID",
        "Date/Time (sampling start)",
        "Date/Time (sampling end)",
        "Method comm (VB: vacuum-filled glass bottl...)",
        "SF6 [pptv]",
        tabulated,
    )
    b = records("ID", "SamplingStart", "SamplingEnd", "Method", "SF6 [ppt]", original)
    return {
        "tabular_count": len(a),
        "original_count": len(b),
        "common_key_count": len(a.keys() & b.keys()),
        "only_original": [list(k) for k in sorted(b.keys() - a.keys())],
        "only_tabular": [list(k) for k in sorted(a.keys() - b.keys())],
        "mismatched_values": [
            {"key": k, "tabular_pptv": a[k], "original_pptv": b[k]}
            for k in sorted(a.keys() & b.keys())
            if a[k] != b[k]
        ],
    }


def wind_profile(sodar, minimum, maximum):
    bins = defaultdict(list)
    for r in sodar:
        if not (
            r["DataTime"].startswith("2017-02-14")
            and minimum <= float(r["Alt."]) <= maximum
        ):
            continue
        if not all(r[k] in ("10", "11") for k in ["U[QCC]", "V[QCC]"]):
            continue
        if all(r.get(k) for k in ("U", "V", "sigU", "sigV")):
            bins[minute(r["DataTime"])].append(
                [float(r[k]) for k in ("U", "V", "sigU", "sigV")]
            )
    return {t: np.mean(v, axis=0) for t, v in bins.items()}


def transport(rows, winds, phase, east0, north0, proj, memory_s, step_s):
    # A horizontal Gaussian Green function. Variance follows the long-time Taylor
    # limit K = sigma^2 * T_L. Total horizontal integral of each packet is one.
    # This benchmark returns only ordering: no stack mass, chemical or deposition input.
    start, end = (420, 480) if phase == "M" else (765, 855)
    obs = [r for r in rows if r["Sample ID"][0] == phase]
    stop = max(minute(r["Date/Time (sampling end)"]) for r in obs)
    times = np.arange(start * 60, stop * 60 + step_s, step_s)
    met = np.array(
        [winds[math.ceil((s + step_s * 0.5) / 1800) * 30] for s in times[:-1]]
    )
    dx = np.vstack((np.zeros((1, 2)), np.cumsum(met[:, :2] * step_s, axis=0)))
    var = np.vstack(
        (np.zeros((1, 2)), np.cumsum(2 * memory_s * met[:, 2:] ** 2 * step_s, axis=0))
    )
    launches = np.flatnonzero(times[:-1] < end * 60)
    pairs = []
    for r in obs:
        lo, hi = (
            minute(r[k]) * 60
            for k in ("Date/Time (sampling start)", "Date/Time (sampling end)")
        )
        assert (hi - lo) // 60 == int(r["Obs duration [min] (of sampling)"])
        xy = np.array(proj.transform(float(r["Longitude"]), float(r["Latitude"]))) - [
            east0,
            north0,
        ]
        weights = []
        for i in np.flatnonzero((times[:-1] >= lo) & (times[:-1] < hi)):
            rel = launches[launches <= i]
            # Both source emission and sampling represent midpoints of finite intervals.
            age_var = (var[i] + var[i + 1]) * 0.5 - (var[rel] + var[rel + 1]) * 0.5
            age_dx = (dx[i] + dx[i + 1]) * 0.5 - (dx[rel] + dx[rel + 1]) * 0.5
            good = np.all(age_var > 0, axis=1)
            vv = age_var[good]
            dd = xy - age_dx[good]
            kernel = np.exp(-0.5 * np.sum(dd * dd / vv, axis=1)) / (
                2 * math.pi * np.sqrt(np.prod(vv, axis=1))
            )
            weights.append(np.sum(kernel) * step_s / (60 * (end - start)))
        pairs.append(
            dict(
                station=r["Sample ID"],
                phase=phase,
                start=r["Date/Time (sampling start)"],
                duration_min=int(r["Obs duration [min] (of sampling)"]),
                observed_pptv=(float(r["SF6 [pptv]"]) if r["SF6 [pptv]"] else None),
                score_per_m2=float(np.mean(weights)),
                horizontal_distance_m=float(np.linalg.norm(xy)),
            )
        )
    return pairs


def summarise(pairs):
    values = np.array(
        [r["observed_pptv"] if r["observed_pptv"] is not None else -1 for r in pairs]
    )
    scores = np.array([r["score_per_m2"] for r in pairs])
    detected = values > 0
    n = int(np.sum(detected))
    total = len(pairs)
    # All censored observations tie below the first detection. No substituted concentration is averaged.
    auc = None
    if n and n < total:
        auc = float(
            (rankdata(scores)[detected].sum() - n * (n + 1) / 2) / (n * (total - n))
        )
    return {
        "samples": total,
        "quantified": n,
        "below_30_pptv": total - n,
        "maximum_measured_pptv": float(values.max()),
        "per_window_spearman": float(spearmanr(values, scores).statistic),
        "detected_vs_censored_auc": auc,
        "sites": len({r["station"] for r in pairs}),
    }


def archive_digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def main(archive, dest):
    with ZipFile(archive / "series.zip") as z:
        rows = table(z, "datasets/BTEX_SF6.tab", True)
    with ZipFile(archive / "original.zip") as z:
        original = table(z, "OriginalFiles/BTEX_SF6.dat")
        sodar = table(z, "OriginalFiles/BTEX_SODAR.dat")
        plant = table(z, "OriginalFiles/BTEX_Incinerator.dat")[0]
    comparison = compare_samples(rows, original)
    assert (comparison["common_key_count"], len(comparison["mismatched_values"])) == (
        79,
        3,
    )
    proj = Transformer.from_crs(4326, 32632, always_xy=True)
    east, north = proj.transform(float(plant["Lon. [E]"]), float(plant["Lat. [N]"]))
    results = []
    base = {}
    for level in [(315, 345), (345, 395)]:
        winds = wind_profile(sodar, *level)
        for memory in (60, 120, 240):
            for dt in (30, 60):
                for phase in ("M", "A"):
                    pairs = transport(rows, winds, phase, east, north, proj, memory, dt)
                    results.append(
                        dict(
                            band_m_asl=level,
                            memory_s=memory,
                            step_s=dt,
                            phase=phase,
                            **summarise(pairs),
                        )
                    )
                    if level == (315, 345) and memory == 120 and dt == 30:
                        base[phase] = pairs
    dest.mkdir(parents=True, exist_ok=True)
    result = {
        "primary_data_doi": "10.1594/PANGAEA.898761",
        "measurement_reconciliation": comparison,
        "reported_primary": {k: summarise(v) for k, v in base.items()},
        "sensitivity": results,
        "exclude_source_conflicts": {
            k: summarise(
                [
                    r
                    for r in v
                    if (r["station"], r["start"])
                    not in {
                        (x["key"][0], x["key"][1])
                        for x in comparison["mismatched_values"]
                    }
                ]
            )
            for k, v in base.items()
        },
        "distance_only_reference": {
            k: summarise([dict(r, score_per_m2=-r["horizontal_distance_m"]) for r in v])
            for k, v in base.items()
        },
        "archive_sha256": {
            k: archive_digest(archive / k) for k in ["series.zip", "original.zip"]
        },
    }
    (dest / "observational-replay.json").write_text(json.dumps(result, indent=2) + "\n")
    with (dest / "paired-windows.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=base["M"][0].keys())
        writer.writeheader()
        for v in base.values():
            writer.writerows(v)
    print(json.dumps(result["reported_primary"], indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("dest", type=Path)
    a = p.parse_args()
    main(a.archive, a.dest)
