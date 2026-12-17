"""Score pressure-aware transfer without reusing the three verification winds."""

import hashlib
import json
from datetime import timedelta

import numpy as np
from periods import PARENT, args, dates

# isort: split
from geographical import general, utc
from panel import SITES, calendar, encode, install, read, require, save
from prior import digest
from reconstruct import split_utc, vectors
from score import avg, compare, meteorological, skill, skill_set

VARIANTS = ("S", "S_post", "H", "H_post", "L", "L_post")


def receipt(logs, meta):
    keys = {r["key"] for r in meta}
    trace = {}
    for n in {r["chunk"] for r in meta} - {0}:
        part = {r["key"]: r["digest"] for r in meta if r["chunk"] in (n, 0)}
        require(set(part) == keys, "Missing pressure series")
        trace[n] = hashlib.sha256(json.dumps(part, sort_keys=True).encode()).hexdigest()
    for t, r in logs:
        require(len(r["sources"]) == 2, "Interpolation needs a pair")
        for t0, part in zip((t, t + timedelta(hours=1)), r["sources"], strict=True):
            n, offset = split_utc(t0)
            require(
                part["index"] == n
                and part["offset"] == offset
                and part["digest"] == trace[n],
                "Forcing shifted",
            )


def verified(a, parent, subset=None):
    stage = a.stage.parent if parent else a.stage
    data = PARENT / "data" if parent else a.data
    full = calendar() if parent else dates()
    origin = read(data / "prior.json")
    with np.load(stage / "panel.npz", allow_pickle=False) as archive:
        z = dict(archive)
    require(
        tuple(origin["targets"]) == SITES and origin["hours"] == len(full),
        "Wrong calibration",
    )
    require(z["utc"].tolist() == [utc(t) for t in full], "Different dates")
    for k, target in origin["sha256_f64"].items():
        require(digest(z[k]) == target, "Corrupt station panel")
    for k in SITES:
        for period in origin["origin"][k]:
            valid = [t for t in full if utc(t)[:7] == period["excluded_from"][:7]]
            require(
                len(valid) == period["hours"]
                and utc(valid[0]) >= period["excluded_from"],
                "Chronology",
            )
    resolved = np.array([s not in SITES for s in z["sites"]])
    rows = []
    direct = {}
    maxima = []
    signatures = hashlib.sha256()
    folder = a.stage / ("parent" if parent else "fresh")
    for i, t in enumerate(full[:subset]):
        path = folder / (t.strftime("%Y%m%d-%H") + ".json")
        r = read(path)
        keys = set(r["projections"])
        require(
            r["utc"] == utc(t) and keys == set(VARIANTS), "Missing or wrong projection"
        )
        donors = set(
            z["sites"][resolved & (z["speed"][i] >= 0.5) & np.isfinite(z["bearing"][i])]
        )
        require(
            donors == set(r["used"]) and len(donors) == len(r["used"]),
            "Station inclusion",
        )
        for nm, pr in {"P": r["raw"], **r["projections"]}.items():
            repeat = not parent and i % 72 in (0, 36, 71) and nm.endswith("_post")
            require(("direct" in pr) == repeat, "Replay missing or on wrong hour")
            maxima.append(pr)
            if repeat:
                proof = pr["direct"]
                maxima.append(proof["reference"])
                require(
                    max(proof["max_error_m_s"], proof["all_surface"]) < 1e-5,
                    "Native disagreement",
                )
                direct.setdefault(utc(t), {})[nm] = dict(
                    maximum_m_s=proof["max_error_m_s"],
                    surface=proof["all_surface"],
                    hashes=proof["reference"]["hashes"],
                )
        signatures.update(encode(r))
        rows.append((t, r))
    if not subset:
        receipt(rows, read(data / "profiles.json"))
    worst = {
        key: max(r[key] for r in maxima)
        for key in ("mean_abs_div", "max_abs_div", "closure")
    }
    require(
        worst["mean_abs_div"] < 1e-10
        and worst["max_abs_div"] < 1e-7
        and worst["closure"] < 1e-8,
        "Conservation",
    )
    return (
        z,
        rows,
        dict(
            sha256=signatures.hexdigest(),
            maxima=worst,
            replays=direct,
            native=sum(map(len, direct.values())),
        ),
    )


def delta(s, d, v, w, sel):
    hit = np.isfinite(s) & sel
    ok = hit & np.isfinite(d) & (s >= 0.5)
    o = meteorological(s, d)
    return dict(
        n=int(hit.sum()),
        vectors=int(ok.sum()),
        mae=avg((abs(abs(w) - s) - abs(abs(v) - s))[hit]),
        vector_mae=avg((abs(w - o) - abs(v - o))[ok]),
        vector_change=avg(abs(w[hit] - v[hit])),
        speed_change=avg(abs(w[hit]) - abs(v[hit])),
    )


def independent(a, stamps, inputs):
    _, _, _, ref = general(a)
    out = {}
    where = [
        i
        for i, t in enumerate(stamps)
        if all(utc(t + timedelta(hours=h)) in ref for h in (-1, 0, 1))
    ]
    if not where:
        return None
    s, d = [
        np.array(
            [
                [ref[utc(stamps[j] + timedelta(hours=h))][k] for j in where]
                for h in (-1, 0, 1)
            ],
            float,
        )
        for k in ("speed_m_s", "from_deg")
    ]
    opts = {k: x[where, -1] for k, x in inputs.items() if not k.startswith("input")}
    out["unshifted"] = compare(s[1], d[1], opts, np.ones(len(where), bool))
    keep = np.all(np.isfinite(s), axis=0)
    d[:, ~np.all(np.isfinite(d) & (s >= 0.5), axis=0)] = np.nan
    out["shifts"] = {
        str(h): compare(s[i], d[i], opts, keep) for i, h in enumerate((-1, 0, 1))
    }
    return out


def assess(a, parent, subset=None):
    z, rows, audit = verified(a, parent, subset)
    stamps = [t for t, r in rows]
    n = len(rows)
    dirs = [z["sites"].tolist().index(k) for k in SITES]
    s, d = [z[k][:n, dirs] for k in ("speed", "bearing")]
    lag = z["previous_speed"][:n]
    series = {
        k: vectors(np.array([r["methods"][k] for t, r in rows]))
        for k in rows[0][1]["methods"]
    }
    require(
        all(v.shape == (n, 4) and np.isfinite(v).all() for v in series.values()),
        "Bad vector series",
    )
    main = {k: v[:, :3] for k, v in series.items() if not k.startswith("input")}
    before = {k: v[:, :3] for k, v in series.items() if k.startswith("input")}
    pts = {"point_" + k: vectors(z[k][:n]) for k in ("H", "L")}
    methods = {**main, **before, **pts}
    flags = np.ones(n, bool)
    report = skill_set(s, d, main, flags)
    stages = skill_set(s, d, methods, flags)
    bymonth = {
        m: skill_set(s, d, main, np.array([utc(t)[:7] == m for t in stamps]))
        for m in sorted(set(utc(t)[:7] for t in stamps))
    }
    previous = {}
    separate = {}
    paired = {}
    gate = {}
    for j, key in enumerate((*SITES, "all")):
        sel = (
            np.ones(s.shape, bool)
            if key == "all"
            else np.broadcast_to(np.arange(3) == j, s.shape)
        )
        same = sel & np.isfinite(lag) & np.isfinite(s)
        previous[key] = {
            k: skill(s[same], abs(x[same]))
            for k, x in dict(previous=lag, **main, **pts).items()
        }
        steps = {}
        for q in ("H", "L"):
            for name in (q, q + "_post"):
                for src, dst in (
                    ("point_" + q, "input_" + name),
                    ("input_" + name, name),
                    ("point_" + q, name),
                ):
                    steps[src + "_to_" + dst] = delta(
                        s, d, methods[src], methods[dst], sel
                    )
        separate[key] = steps
        paired[key] = {}
        for day in sorted(set(t.date() for t in stamps)):
            mask = sel & np.array([t.date() == day for t in stamps])[:, None]
            paired[key][day.isoformat()] = {
                k: delta(s, d, main[k], main[k + "_post"], mask)
                for k in ("S", "H", "L")
            }
        l, r = [report[key]["scores"][q] for q in ("L", "L_post")]
        gate[key] = dict(
            lower_speed=r["nmae"] < l["nmae"],
            lower_vector=r["vector_mae"] < l["vector_mae"],
            calm_hits=r["hits"] >= l["hits"],
            false_alarms=r["false"] <= l["false"],
            nmae20=r["nmae"] <= 0.20,
        )
        print(
            "parent" if parent else "fresh",
            key,
            "n",
            r["n"],
            " -> ".join(
                f"{e['nmae']:.3%} {e['bias']:+.3f} {e['vector_mae']:.3f} {e['hits']}/{e['calm']} F{e['false']}"
                for e in (l, r)
            ),
            flush=True,
        )
    return dict(
        hours=n,
        first=utc(stamps[0]),
        last=utc(stamps[-1]),
        audit=audit,
        main=report,
        all_stages=stages,
        monthly=bymonth,
        previous=previous,
        separate=separate,
        daily=paired,
        check=gate,
        mazzucca=independent(a, stamps, series),
    )


def run(a):
    install(a.project)
    if a.probe:
        assess(a, True, a.probe)
        return
    record = {k: assess(a, k == "parent") for k in ("parent", "fresh")}
    require(record["fresh"]["audit"]["native"] == 36, "Incomplete verification")
    out = a.data / "projection-proof.json"
    if a.write:
        save(out, record)
    require(encode(record) == out.read_bytes(), "Verification mismatch")


if __name__ == "__main__":
    p = args()
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--probe", type=int)
    mode.add_argument("--write", action="store_true")
    run(p.parse_args())
