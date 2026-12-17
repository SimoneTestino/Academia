"""Audit low wind bins and rolling transitions without altering the source flags."""

import argparse
import hashlib
from pathlib import Path

import numpy as np
from records import BEGIN, HERE, HOUR, ORIGINAL, N, compare, read, require

CALENDAR = [BEGIN + h * HOUR for h in range(N)]
YR = np.array([t.year for t in CALENDAR])
MO = np.array([t.month for t in CALENDAR])
FEB29 = np.array([(t.month, t.day) == (2, 29) for t in CALENDAR])
YEARS = [2021, 2022, 2023, 2025, 2026]
SLOTS = np.array([np.flatnonzero((YR == yr) & (MO <= 11) & ~FEB29) for yr in YEARS])
require(SLOTS.shape == (5, 334 * 24), "Calendar length")


def counts(s, d):
    values = np.asarray(s).reshape(-1)
    bearings = np.asarray(d).reshape(-1)
    n = len(values)
    require((values >= 0).all() and len(bearings) == n, "Invalid observation")

    def record(idx):
        b = bearings[idx]
        return dict(
            n=len(b),
            absent=int((b == -99).sum()),
            special=int(((b <= 0) & (b != -99)).sum()),
            beyond360=int((b > 360).sum()),
            resolved=int(((b > 0) & (b <= 360)).sum()),
        )

    return dict(
        n=n,
        mean_m_s=float(values.mean() / 10) if n else None,
        tenths=np.bincount(values.astype(int), minlength=11)[:11].tolist(),
        above_one=int((values > 10).sum()),
        directions={
            "zero": record(values == 0),
            "one_four": record((values > 0) & (values < 5)),
            "five_nine": record((values >= 5) & (values < 10)),
            "one_or_more": record(values >= 10),
        },
    )


def total(x):
    return np.r_[0, np.cumsum(x)].astype(int)


def changes(s):
    # Compute once per UTC day. The date belongs to the later block.
    good = s >= 0
    low = good & (s < 10)
    dates = np.arange(0, N, 24)
    daily_ok = total(good.reshape(-1, 24).any(axis=1))
    out = {}
    for name, flag in (
        ("through_two", good & (s <= 2)),
        ("positive_to_four", good & (s >= 1) & (s <= 4)),
    ):
        out[name] = {}
        for yr in (2022, 2023, 2024, 2025):
            test = dates[YR[dates] == yr]
            length = 90 * 24
            require(test[0] >= length and test[-1] + length <= N, "Windows")

            def window(at):
                a, b, c = total(low), total(flag), total(good)
                return (
                    a[at + length] - a[at],
                    b[at + length] - b[at],
                    c[at + length] - c[at],
                    daily_ok[at // 24 + 90] - daily_ok[at // 24],
                )

            left = window(test - length)
            right = window(test)
            ok = (left[0] >= 96) & (right[0] >= 96) & (left[3] >= 60) & (right[3] >= 60)
            record = dict(eligible=int(ok.sum()))
            if ok.any():
                # Keep the earliest max, using exact integer cross-multiplication.
                best = None
                for pos in np.flatnonzero(ok):
                    n1, n2 = int(left[0][pos]), int(right[0][pos])
                    c1, c2 = int(left[1][pos]), int(right[1][pos])
                    den = n1 * n2
                    num = abs(c2 * n1 - c1 * n2)
                    if best is None or num * best[1] > den * best[0]:
                        best = num, den, pos
                j = best[2]
                at = int(test[j])

                def describe(start, info):
                    end = start + length
                    positions = np.flatnonzero(good[start:end]) + start
                    actual = np.flatnonzero(flag[start:end]) + start
                    span = lambda indexes: (
                        [
                            CALENDAR[indexes[u]].isoformat(timespec="hours") + "Z"
                            for u in (0, -1)
                        ]
                        if len(indexes)
                        else []
                    )
                    return dict(
                        below_one=int(info[0][j]),
                        in_bin=int(info[1][j]),
                        observed=int(info[2][j]),
                        days=int(info[3][j]),
                        observed_span=span(positions),
                        bin_span=span(actual),
                    )

                record.update(
                    break_utc=CALENDAR[at].date().isoformat(),
                    change=float(right[1][j] / right[0][j] - left[1][j] / left[0][j]),
                    before=describe(at - length, left),
                    after=describe(at, right),
                )
            out[name][str(yr)] = record
    return out


def panel(s, d):
    good = s >= 0
    common = SLOTS[:, np.all(good[SLOTS], axis=0)]

    def report(rows):
        if not rows.size:
            return None
        return counts(s[rows], d[rows])

    rows = common.shape[1]
    result = dict(
        slots=rows,
        eligible=rows >= 24 * 90,
        pre=report(common[:3]),
        post=report(common[3:]),
        years={str(k): report(t) for k, t in zip(YEARS, common, strict=True)},
    )
    history = {}
    for date in range(0, N, 24):
        t = CALENDAR[date]
        if t.day != 1:
            continue
        matched = (YR == t.year) & (MO == t.month)
        idx = np.flatnonzero(matched & good)
        history[t.strftime("%Y-%m")] = dict(
            expected=int(matched.sum()),
            accepted=len(idx),
            tenths=np.bincount(s[idx].astype(int), minlength=11)[:11].tolist(),
            mean_m_s=float(s[idx].mean() / 10) if len(idx) else None,
        )
    return dict(matched=result, months=history, dates=changes(s))


def summarise(results, keys):
    choose = [k for k in keys if results[k]["matched"]["eligible"]]
    result = {"eligible": choose, "excluded": [k for k in keys if k not in choose]}
    for name, band in (
        ("zero", slice(0, 1)),
        ("positive_to_four", slice(1, 5)),
        ("calm", slice(0, 5)),
        ("through_two", slice(0, 3)),
        ("exactly_five", slice(5, 6)),
    ):
        stations = [results[k]["matched"] for k in choose]

        def q(rows):
            return sum(rows["tenths"][band]), rows["n"]

        def pct(k):
            xs = [q(r[k]) for r in stations]
            return dict(
                bin=sum(h[0] for h in xs),
                hours=sum(h[1] for h in xs),
                equal_weight_pct=sum(count / n for count, n in xs) * 100 / len(xs),
            )

        sign = [
            np.sign(q(r["post"])[0] * q(r["pre"])[1] - q(r["pre"])[0] * q(r["post"])[1])
            for r in stations
        ]
        result[name] = dict(
            pre=pct("pre"),
            post=pct("post"),
            fall=sign.count(-1),
            rise=sign.count(1),
            same=sign.count(0),
        )
    return result


def run(a):
    tables = {}
    receipts = read(HERE / "data/receipts.json")
    for key, source in receipts.items():
        with np.load(a.work / (key + ".npz"), allow_pickle=False) as data:
            s, d = data["speed"], data["bearing"]
        require(
            s.shape == d.shape == (N,)
            and int((s >= 0).sum()) == source["accepted_speed"],
            "Series support",
        )
        rec = panel(s, d)
        rec["sha256"] = hashlib.sha256(
            np.column_stack([s, d]).astype("<f8").tobytes()
        ).hexdigest()
        tables[key] = rec
    selections = dict(
        original=sorted(ORIGINAL),
        additional=sorted(set(tables) - ORIGINAL),
        all=sorted(tables),
    )
    conclusion = {k: summarise(tables, comp) for k, comp in selections.items()}
    for key, h in conclusion.items():
        print(key, len(h["eligible"]), h["calm"], flush=True)
    compare(dict(sites=tables, comparison=conclusion), "change", a.write)
    if a.earlier:
        with np.load(a.work / "earlier.npz", allow_pickle=False) as archive:
            tables["ME00200"] = panel(archive["speed"], archive["bearing"])
        early = {k: summarise(tables, comp) for k, comp in selections.items()}
        compare(
            dict(
                station="ME00200",
                alternate_version_for_year=2023,
                replay=tables["ME00200"],
                comparison=early,
            ),
            "earlier",
            a.write,
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("--write", action="store_true")
    p.add_argument("--earlier", action="store_true")
    run(p.parse_args())
