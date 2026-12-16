"""Descriptive contrasts within existing monitoring data. Use the same OPAS slot for wind and pollutants."""

from pathlib import Path
import argparse
import json
import numpy as np

DATA = Path(__file__).resolve().parents[1] / "data"
SECTORS = ["N", "NE", "E", "SE", "S", "SW", "W", "NW"]
CODES = ("1043", "1044", "1187")
VARIABLES = ("NO2", "BENZENE")


def describe(v, minimum=1):
    a = dict(n=len(v))
    if len(v) >= minimum:
        a.update(
            zip(
                ("q1", "median", "q3"),
                map(float, np.quantile(v, [0.25, 0.5, 0.75])),
                strict=True,
            )
        )
    return a


def split(x, speed, group):
    v = group & (speed < 0.5)
    w = group & (speed >= 0.5)
    return dict(calm=describe(x[v]), other=describe(x[w]))


def strata(x, speed, m, groups):
    vals = {}
    for i in np.unique(groups):
        k = groups == i
        r = split(x, speed, m & k)
        if min(t["n"] for t in r.values()) >= 3:
            vals[str(i)] = r["calm"]["median"] - r["other"]["median"]
    u = np.array(list(vals.values()))
    return dict(
        groups=len(np.unique(groups)),
        kept=len(u),
        positive=int((u > 0).sum()),
        zero=int((u == 0).sum()),
        median=float(np.median(u)) if u.size else None,
        values=vals,
    )


def run(x, speed, bearing, common):
    d, h = np.divmod(np.arange(len(x)), 24)
    mask = np.isfinite(speed) & (speed >= 0) & np.isfinite(x) & (x >= 0)
    if np.any(common & ~mask):
        raise ValueError("Common sample includes an invalid pair")
    u = split(x, speed, mask)
    u["paired_n"] = int(mask.sum())
    u["negative_air"] = int(np.sum(x < 0))
    u["missing_air"] = int(np.isnan(x).sum())
    u["common"] = split(x, speed, common)
    u["intermediate"] = describe(x[mask & (speed >= 0.5) & (speed < 2)])
    u["breeze"] = describe(x[mask & (speed >= 2)])
    u["within_clock_hour"] = strata(x, speed, mask, h)
    u["within_day"] = strata(x, speed, mask, d + 1)
    diffs = []
    for i in np.unique(d):
        r = split(x, speed, mask & (d != i))
        diffs.append(r["calm"]["median"] - r["other"]["median"])
    u["omit_date_difference_range"] = [min(diffs), max(diffs)]
    resolved = mask & (speed >= 0.5) & (bearing >= 0) & (bearing <= 360)
    sector = np.floor(((bearing + 22.5) % 360) / 45.0)
    u["by_bearing"] = {
        label: describe(x[resolved & (sector == i)], 10)
        for i, label in enumerate(SECTORS)
    }
    if sum(t["n"] for t in u["by_bearing"].values()) != resolved.sum():
        raise ValueError("Directional coverage does not reconcile")
    if (
        u["other"]["n"] != u["intermediate"]["n"] + u["breeze"]["n"]
        or u["paired_n"] != u["other"]["n"] + u["calm"]["n"]
    ):
        raise ValueError("Wind class count mismatch")
    return u


def compute(source):
    values = np.array(source["values"], dtype=float)
    if values.shape != (1056, 8) or source["units"] != ["m/s", "°"] + ["µg/m³"] * 6:
        raise ValueError("Wrong length, dimensions or units")
    if (source["first"], source["last"]) != (
        "2026-11-01T00",
        "2026-12-14T23",
    ) or source["columns"][:2] != ["speed", "from_deg"]:
        raise ValueError("Unexpected time axis or fields")
    out = {}
    for period, v in (("2026-11", values[:720]), ("2026-12-01_14", values[720:])):
        speed, bearing = v[:, :2].T
        w = dict(
            slots=len(v),
            missing_wind=int(np.isnan(speed).sum()),
            negative_wind=int(np.sum(speed < 0)),
            wind_at="1043",
        )
        for var in VARIABLES:
            matrix = v[:, [source["columns"].index(key + "_" + var) for key in CODES]]
            common = (
                (np.isfinite(matrix) & (matrix >= 0)).all(axis=1)
                & np.isfinite(speed)
                & (speed >= 0)
            )
            w[var] = {
                k: run(x, speed, bearing, common)
                for k, x in zip(CODES, matrix.T, strict=True)
            }
        out[period] = w
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    o = compute(json.loads((DATA / "pairs.json").read_bytes()))
    dest = DATA / "contrasts.json"
    if args.write:
        dest.write_text(json.dumps(o, separators=(",", ":"), allow_nan=False) + "\n")
    elif o != json.loads(dest.read_bytes()):
        raise ValueError("Unexpected change in paired results")
    for period, w in o.items():
        print(period, w["slots"], "wind gaps", w["missing_wind"])
        for var in VARIABLES:
            for k, v in w[var].items():
                print(
                    var,
                    k,
                    *(
                        f"{v[g]['n']}:{v[g].get('median')}"
                        for g in ("calm", "other", "intermediate", "breeze")
                    ),
                    "adjusted contrasts",
                    *[
                        f"{v[g]['positive']}/{v[g]['kept']} {v[g]['median']}"
                        for g in ("within_clock_hour", "within_day")
                    ],
                    "omit-day",
                    *(round(x, 3) for x in v["omit_date_difference_range"]),
                )
