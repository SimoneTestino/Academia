"""Direct standardisation within common month and recorded-maximum bands."""

from argparse import ArgumentParser
from pathlib import Path

import numpy as np
from records import HERE, compare, read, require
from summer import MONTHS, SLOTS, YEARS

MONTH = np.repeat(MONTHS, [30 * 24, 31 * 24, 31 * 24])


def rough(p):
    u, v = p.T
    return dict(
        pairs=len(p),
        mean_calm=int((u < 5).sum()),
        maximum_calm=int((v < 5).sum()),
        low_mean_only=int(((u < 5) & (v >= 5)).sum()),
        maximum_zero=int((v == 0).sum()),
        above_maximum=int((u > v).sum()),
        mean_tenths=int(u.sum()),
        maximum_tenths=int(v.sum()),
    )


def average(p, w):
    require(len(p) == len(w) and (w >= 0).all(), "Weights")
    if w.sum() == 0:
        return None
    u, v = p.T
    metric = lambda m: float(np.average(m, weights=w))
    return dict(
        mean_m_s=metric(u) / 10,
        maximum_m_s=metric(v) / 10,
        zero=metric(u == 0),
        positive_low=metric((u > 0) & (u < 5)),
        calm=metric(u < 5),
        maximum_calm=metric(v < 5),
    )


def pairs(x, months):
    # A and B have identical coverage of calendar hours before standardisation.
    n = x.shape[1]
    require(x.shape == (2, n, 2) and len(months) == n and (x >= 0).all(), "Calendar")
    group = x[:, :, 1] + (months.astype(int) - 6) * 1001
    counts = np.array([np.bincount(vals, minlength=3003) for vals in group])
    result = dict(slots=n, matched=[average(p, np.ones(n)) for p in x])
    for minimum in (1, 5):
        common = np.min(counts, axis=0)
        common[common < minimum] = 0
        effective = int(common.sum())
        both = []
        for label, p in zip(group, x, strict=True):
            freq = np.bincount(label, minlength=3003)
            # Each population contributes the same total at every retained maximum.
            w = common[label] / freq[label]
            np.testing.assert_allclose(
                np.bincount(label, weights=w, minlength=3003),
                common,
                atol=1.0e-9,
                rtol=0.0,
            )
            both.append(average(p, w))
        if effective:
            require(
                abs(both[0]["maximum_m_s"] - both[1]["maximum_m_s"]) < 1.0e-10,
                "Mismatched maxima",
            )
            require(
                abs(both[0]["maximum_calm"] - both[1]["maximum_calm"]) < 1.0e-10,
                "Mismatched low maximum",
            )
        result["minimum_" + str(minimum)] = dict(
            weight=effective,
            strata=int((common > 0).sum()),
            included=(n >= 720 and effective >= 240),
            adjusted=both,
        )
    return result


def one(work, k, ref):
    with np.load(work / (k + "-summer.npz"), allow_pickle=False) as data:
        x = data["observed"]
    require(x.shape == (3, SLOTS, 2), "Season shape")
    valid = (x >= 0).all(axis=2)
    for yr, n in zip(YEARS, valid.sum(axis=1), strict=True):
        require(n == ref[str(yr)]["valid"], "Year count")
    duo = valid[0] & valid[2]
    all_three = valid.all(axis=0)
    timeline = {
        str(y): {str(m): rough(vals[all_three & (MONTH == m)]) for m in MONTHS}
        for y, vals in zip(YEARS, x, strict=True)
    }
    return dict(control=pairs(x[[0, 2]][:, duo], MONTH[duo]), three=timeline)


def summarise(results, criterion):
    used = [k for k, item in results.items() if item["control"][criterion]["included"]]
    require(len(used) > 0, "No support")
    result = dict(sites=used, excluded=[k for k in results if k not in used])
    for stage in ("matched", "adjusted"):

        def values(key):
            row = results[key]["control"]
            return row[stage] if stage == "matched" else row[criterion][stage]

        record = {}
        for var in (
            "calm",
            "maximum_calm",
            "mean_m_s",
            "maximum_m_s",
            "zero",
            "positive_low",
        ):
            u, v = np.array([[r[var] for r in values(k)] for k in used]).T
            record[var] = dict(
                before=float(u.mean()),
                after=float(v.mean()),
                falls=int((v + 1.0e-12 < u).sum()),
                rises=int((v > u + 1.0e-12).sum()),
            )
        result[stage] = record
    return result


def run(a):
    receipt = read(HERE / "data/maxima.json")
    results = {k: one(a.work, k, vals) for k, vals in receipt.items()}
    weighted = {key: summarise(results, key) for key in ("minimum_1", "minimum_5")}
    for label, q in weighted.items():
        print(label, len(q["sites"]), q["adjusted"]["calm"], q["adjusted"]["mean_m_s"])
    totals = {
        k: sum(r[k] for station in receipt.values() for r in station.values())
        for k in (
            "valid",
            "disagreement",
            "absent_mean_here",
            "absent_mean_in_annual",
            "mean_above_maximum",
            "checked",
        )
    }
    print(totals)
    compare(
        dict(sites=results, weighted=weighted, quality=totals), "peak-check", a.write
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("--write", action="store_true")
    run(p.parse_args())
