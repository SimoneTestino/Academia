"""Independent PDF-coordinate pass and exact block sensitivity for paired panels.

Requires the same two public PDF reports locally, not the raw OMIRL series.
"""

from argparse import ArgumentParser
import hashlib
from itertools import product
import json
from pathlib import Path
import re
import numpy as np
from appendices import HERE, INPUT, need, collect, save


def cells(page, cols):
    def group():
        for x, y, x2, y2, token, *_ in page.get_text("words"):
            if re.fullmatch(r"\d+,\d\d", token):
                yield ((y + y2) / 2, (x + x2) / 2, int(token.replace(",", "")))

    words = sorted(group())
    need(len(words) == 19 * cols, "Unexpected cell count")
    result = []
    prev = -100
    for i in range(19):
        row = words[i * cols : (i + 1) * cols]
        need(row[0][0] - prev > 3 and row[-1][0] - row[0][0] < 1, "Unresolved row")
        prev = row[-1][0]
        horizontal = sorted((x, t) for _, x, t in row)
        need(np.diff([k for k, _ in horizontal]).min() > 7, "Unresolved column")
        result.append([v for _, v in horizontal])
    return np.array(result)


def independent(folder):
    import pymupdf

    original, _ = collect(folder)
    checked = []
    totals = {}
    for y in (2021, 2022):
        f = folder / f"report-{y}.pdf"
        need(
            hashlib.sha256(f.read_bytes()).hexdigest() == INPUT[y][1], "Source changed"
        )
        with pymupdf.open(f) as doc:
            for stamp, (page, data, marginal) in sorted(original.items()):
                if stamp.year != y:
                    continue
                sheet = doc[page - 1]
                width = 6 if y == 2022 and 80 <= page <= 82 else 7
                w = cells(sheet, width)
                need(stamp.strftime("%d/%m/%Y") in sheet.get_text(), "Date changed")
                need(
                    np.array_equal(w[:-1, :6], data)
                    and np.array_equal(w[-1, :6], marginal),
                    "Wind values",
                )
                if width == 7:
                    need(
                        w[-1, -1] == 100000
                        and np.max(np.abs(w[:, :6].sum(axis=1) - w[:, -1])) <= 4,
                        "Margins",
                    )
                checked.append(w.size)
        totals[str(y)] = sum(checked)
        checked.clear()
    return totals


def sensitivity(records):
    # Requiring both triples to be complete makes the calendar-year swap reciprocal.
    months = {m: [d for d in records if int(d["date"][5:7]) == m] for m in range(1, 13)}
    active = [
        m
        for m, days in months.items()
        if all(d["included_common"] for d in days) and len(days) == 6
    ]
    need(len(active) > 1, "No complete year pair")
    output = {}
    for k in ("ME00338", "ME00200", "ME00045"):

        def per_month(m, tag):
            e = [d["trio"][k] for d in months[m]]
            return np.mean([q[tag] for q in e])

        a, b, c = [
            np.array([per_month(m, kind) for m in active])
            for kind in ("degrees", "other_year", "same_campaign")
        ]
        gains = b - a
        variants = (
            np.array(list(product([-1, 1], repeat=len(active)))) @ gains / len(active)
        )
        threshold = gains.mean() - 1e-7
        output[k] = dict(
            correct=round(float(a.mean()), 5),
            other_year=round(float(b.mean()), 5),
            other_day=round(float(c.mean()), 5),
            gain=round(float(gains.mean()), 5),
            favourable_months=int((gains > 1e-7).sum()),
            swaps_as_large=int((variants >= threshold).sum()),
            assignments=len(variants),
        )
    return dict(included_months=active, windows=len(active) * 6, statistics=output)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    table = json.loads((HERE / "data/matching.json").read_text())
    out = dict(
        checked_cells=independent(a.folder), whole_months=sensitivity(table["dates"])
    )
    save("audit", out, a.write)
    print(out)
