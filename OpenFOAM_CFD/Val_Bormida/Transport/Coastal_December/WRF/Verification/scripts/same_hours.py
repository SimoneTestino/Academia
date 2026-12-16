"""Compare simultaneous alternatives on exactly the same support at Dego–Girini."""

import argparse
from datetime import datetime, timedelta
from pathlib import Path
import hashlib
import json
import sys
import numpy as np
from skill_check import prepare, read, PRIMARY, METHODS, field_values, metrics, CALM


def study(project, network, data):
    sys.path.insert(0, str(project / "Transport/Coastal_December/WRF/scripts"))
    old = read(network)["stations"]
    new = read(data / "omirl.json")["stations"]
    receipts = {}
    for code, item in old.items():

        def identify(feed, offset, count):
            slots = [
                (datetime(2026, 12, 5) + timedelta(hours=i)).isoformat() + "Z"
                for i in range(offset, offset + count)
            ]
            if set(slots) != set(feed):
                raise ValueError(
                    f"{code}: the full {count}-hour interval is needed. Use the station acquisition scripts."
                )
            block = [[t, feed[t]["speed_m_s"], feed[t]["from_deg"]] for t in slots]
            return dict(
                start=slots[0],
                last=slots[-1],
                scheduled=count,
                available_speed=sum(a[1] is not None for a in block),
                available_direction=sum(a[2] is not None for a in block),
                sha256=hashlib.sha256(
                    json.dumps(block, allow_nan=False, separators=(",", ":")).encode()
                ).hexdigest(),
            )

        receipts[code] = {
            "development": identify(item["hours"], 0, 96),
            "later_days": identify(new[code]["hours"], 96, 120),
        }
    (s, d, v), models, meta = prepare(project, network, data, True)
    fields = {k: field_values(models[k][:, :, 0]) for k in METHODS}
    fields["mazzucca"] = meta["anchor_speed"], meta["anchor"]
    res = {
        "network": receipts,
        "hour_marker": "UTC interval start, OPAS treated as CET interval starts",
        "primary": PRIMARY[0],
        "roles": "Same-hour reconstructions at a withheld station. Each metric has its own common support.",
    }
    for lo, hi, name in ((0, 96, "development"), (96, 216, "later_days")):
        keep = (
            (np.arange(len(s)) >= lo) & (np.arange(len(s)) < hi) & np.isfinite(s[:, 0])
        )
        base = read(data / "scores.json")[name]["sites"][PRIMARY[0]]["scores"]
        for p, q in fields.values():
            keep &= np.isfinite(p)
        vec = keep & np.isfinite(v[:, 0])
        common = keep & np.isfinite(d[:, 0])
        for p, q in fields.values():
            vec &= np.isfinite(q)
            common &= np.isfinite(q) & (np.abs(q) >= CALM)
        scores = {}
        for k, (p, q) in fields.items():
            w = metrics(
                s[keep, 0],
                d[keep, 0],
                np.where(vec[keep], v[keep, 0], np.nan),
                p[keep],
                q[keep],
                common[keep],
            )
            if (
                w["pairs"] != int(keep.sum())
                or w["vector_pairs"] != int(vec.sum())
                or w["direction_pairs"] != int(common.sum())
            ):
                raise ValueError("Unmatched support")
            if base[k]["pairs"] == w["pairs"]:
                for key in [
                    "mae_m_s",
                    "within20",
                    "observed_calms",
                    "false_calms",
                    "calm_hits",
                    "nmae",
                ]:
                    np.testing.assert_allclose(
                        w[key], base[k][key], atol=1.0e-10, rtol=0.0
                    )
            err = p[keep] - s[keep, 0]
            daily = np.flatnonzero(keep) // 24
            w["mae_m_s_by_utc_day"] = [
                float(np.mean(np.abs(err[daily == i])))
                for i in range(lo // 24, hi // 24)
            ]
            w["mae_m_s_excluding_each_day"] = [
                float(np.mean(np.abs(err[daily != i])))
                for i in range(lo // 24, hi // 24)
            ]
            scores[k] = w
            print(
                name,
                k,
                w["pairs"],
                round(w["mae_m_s"], 3),
                round(w["nmae"], 3),
                w["direction_pairs"],
                w["observed_calms"],
                w["calm_hits"],
                w["false_calms"],
            )
        res[name] = {
            "scores": scores,
            "omitted_speed_hours": [
                meta["hours"][i] for i in range(lo, hi) if not keep[i]
            ],
        }
    return res


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("project", "network", "data"):
        p.add_argument(k, type=Path)
    p.add_argument("--check", action="store_true")
    a = p.parse_args()
    content = (
        json.dumps(
            study(a.project, a.network, a.data),
            indent=2,
            ensure_ascii=False,
            allow_nan=False,
        )
        + "\n"
    )
    dest = a.data / "paired.json"
    if a.check:
        if content != dest.read_text():
            raise ValueError("Released comparison does not match local results")
    else:
        dest.write_text(content)
