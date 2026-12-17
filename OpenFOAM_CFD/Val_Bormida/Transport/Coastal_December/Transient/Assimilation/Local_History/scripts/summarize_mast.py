"""Evaluate the previous-mast study on identical verification hours."""

import numpy as np
from clock_data import OUT, read, require, save
from score import compare, skill


def intervals(times):
    d = np.array([t.month == 12 for t in times])
    day = np.array([t.day for t in times])
    night = np.array([t.hour >= 20 or t.hour < 6 for t in times])
    return dict(
        both=d | ~d,
        november=~d,
        december=d,
        six_days=d & (3 <= day) & (day <= 8),
        later=d & (day >= 9) & (day <= 13),
        latest=d & (day >= 14),
        night=night,
        daylight_proxy=~night,
    )


def control(z, uv):
    x = skill(z, abs(uv))
    require(x["calm"] == x["miss"] + x["hits"], "Calm identity")
    return x


def mast(s, d, prev, v, flag, deep=False):
    valid = flag & np.isfinite(s) & np.isfinite(prev)
    if not valid.any():
        return dict(n=0)
    metrics = compare(s, d, v, valid)
    benchmark = skill(s[valid], prev[valid])
    require(metrics["with_speed"] == benchmark["n"], "Persistence coverage")
    for x in metrics["scores"].values():
        require(
            x["calm"] == x["hits"] + x["miss"] and x["calm"] == benchmark["calm"],
            "Misaligned",
        )
    metrics["persistence"] = benchmark
    metrics["excluded"] = int(flag.sum() - valid.sum())
    if deep:
        tags = {}
        calm = s < 0.5
        rec_prev = prev < 0.5
        for key, f in (
            ("persisting_low", calm & rec_prev),
            ("onset", calm & ~rec_prev),
            ("recovery", ~calm & rec_prev),
            ("other", ~calm & ~rec_prev),
        ):
            take = valid & f
            stats = {k: control(s[take], x[take]) for k, x in v.items()}
            tags[key] = dict(
                n=int(take.sum()), scores=stats, previous=skill(s[take], prev[take])
            )
        require(
            sum(x["n"] for x in tags.values()) == metrics["with_speed"],
            "Transition counts",
        )
        metrics["transition"] = tags
        bands = {}
        for lo, hi in ((0, 0.5), (0.5, 2.0), (2.0, float("inf"))):
            take = valid & (s >= lo) & (s < hi)
            bands[str(lo)] = {k: control(s[take], x[take]) for k, x in v.items()}
        metrics["by_speed_lower"] = bands
    return metrics


def effect(x):
    return dict(
        mean_m_s=float(np.mean(x)),
        median_m_s=float(np.median(x)),
        p90_m_s=float(np.quantile(x, 0.9)),
        max_m_s=float(np.max(x)),
    )


def publish(a, rows, labels):
    def values(k):
        return np.array([r[k] for r in rows])

    masks = intervals(values("time"))
    require(
        [
            int(masks[k].sum())
            for k in ("both", "november", "december", "six_days", "later", "latest")
        ]
        == [431, 72, 359, 144, 120, 47],
        "Block length",
    )
    z = values("observed")
    angle = values("angle")
    prev = values("previous")
    u = {k: np.stack([r["methods"][k] for r in rows]) for k in rows[0]["methods"]}
    shift = {k: np.stack([r["shift"][k] for r in rows]) for k in rows[0]["shift"]}
    for i, r in enumerate(rows[1:]):
        if (r["time"] - rows[i]["time"]).total_seconds() == 3600:
            np.testing.assert_allclose(
                prev[i + 1], z[i], rtol=0.0, atol=0.0, equal_nan=True
            )
    bysite = {}
    for i, key in enumerate(labels):
        bysite[key] = {
            n: mast(
                z[:, i],
                angle[:, i],
                prev[:, i],
                {m: v[:, i] for m, v in u.items()},
                mask,
                i == 3 and n in ("both", "six_days", "later", "latest"),
            )
            for n, mask in masks.items()
        }
        require(
            bysite[key]["both"]["with_speed"]
            == sum(bysite[key][n]["with_speed"] for n in ("night", "daylight_proxy")),
            "Coverage",
        )
        q = bysite[key]["both"]
        print(
            key,
            q["with_speed"],
            [
                (k, round(v["nmae"], 4), v["hits"], v["calm"], v["false"])
                for k, v in {**q["scores"], "last": q["persistence"]}.items()
            ],
            flush=True,
        )
    stack = {
        name: {
            key: {
                site: effect(s[mask, i])
                for i, site in enumerate(["ferrania", "cengio"])
            }
            for key, s in shift.items()
        }
        for name, mask in masks.items()
    }
    dst = OUT / "comparison.json"
    values_out = dict(stations=bysite, at_60_m=stack)
    if a.write:
        save(dst, values_out)
    require(read(dst) == values_out, "Scores changed")
