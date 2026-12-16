"""Independent check using the standard library only."""

import json
from pathlib import Path
from statistics import median
import math

p = Path(__file__).resolve().parents[1] / "data"
j = json.loads((p / "pairs.json").read_bytes())
r = json.loads((p / "contrasts.json").read_bytes())
a = json.loads((p / "channel-audit.json").read_bytes())
hist = json.loads((p / "november-archive.json").read_bytes())


def check(test):
    if not test:
        raise ValueError("The station comparison was not reproduced")


def close(x, y):
    check(math.isclose(x, y, abs_tol=1.0e-10))


def valid(t):
    return t is not None and math.isfinite(t) and t >= 0


def compare(speed, obs, report):
    pairs = [(s, x) for s, x in zip(speed, obs, strict=True) if valid(s) and valid(x)]
    for name, predicate in (
        ("calm", lambda v: v < 0.5),
        ("other", lambda v: v >= 0.5),
        ("intermediate", lambda v: 0.5 <= v < 2),
        ("breeze", lambda v: v >= 2),
    ):
        values = [x for s, x in pairs if predicate(s)]
        check(len(values) == report[name]["n"])
        close(median(values), report[name]["median"])


def splitdiff(pairs):
    return median(v for s, v in pairs if s < 0.5) - median(
        v for s, v in pairs if s >= 0.5
    )


for info in j["source"].values():
    check(info["shared_hours"] == 384 and not any(info["revisions"].values()))
for key, t in (("2026-11", j["values"][:720]), ("2026-12-01_14", j["values"][720:])):
    q = r[key]
    check(len(t) == q["slots"])
    speed = [row[0] for row in t]
    for i, c in enumerate(j["columns"][2:], 2):
        st, poll = c.split("_")
        v = [row[i] for row in t]
        compare(speed, v, q[poll][st])
        if key == "2026-11":
            both = [
                z
                for z in zip(speed, v, hist[c], strict=True)
                if all(valid(x) for x in z)
            ]
            check(len(both) == a[c]["same_slot_n"])
            for index, label in [(1, "feed"), (2, "archive")]:
                close(
                    splitdiff([(z[0], z[index]) for z in both]),
                    a[c][label + "_delta_paired"],
                )
check(all(not valid(s[0]) for s in j["values"][-24:]))
check(all(valid(s[0]) for s in j["values"][:-24]))
print(
    "12 contrasts, four speed bands, six paired archives and missing wind dates checked"
)
