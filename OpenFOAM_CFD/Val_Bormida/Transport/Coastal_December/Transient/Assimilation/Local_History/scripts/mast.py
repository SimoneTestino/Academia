"""A causal wind perturbation at the fourth mast on the registered ICON volume."""

import hashlib
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from clock_data import OUT, PARENT, get, past, targets

# isort: split
# clock_data resolves the two existing projection modules in both layouts.
import periods as pd
import projection_panel as pp
import reconstruct as rc
from geographical import general
from panel import SITES, encode, install, read, require, save
from score import meteorological
from transfer import adjusted, constrained

REPLAY = ("20261105-00", "20261203-00", "20261205-00", "20261208-00", "20261212-00")
LABELS = (*SITES, "1043")


def controls(a):
    parent = SimpleNamespace(
        data=PARENT / "data", stage=a.stage.parent, native=a.native, project=a.project
    )
    old = pp.prepare(parent)
    fresh = pp.prepare(a, pd.dates())
    for name in ("xy", "ground", "agl"):
        np.testing.assert_array_equal(getattr(old.geo, name), getattr(fresh.geo, name))
    np.testing.assert_array_equal(old.sites, fresh.sites)
    table = pp.load_basis(parent)
    return old, fresh, table


def probe(b, spots, v):
    return np.array([b.geo.wind(v, s) for s in spots])


def stack(b, v):
    s = rc.evaluate(b.geo, b.points, b.sites, v)["stack_grid"]["60"]
    return rc.vectors(np.array(s))


def setup(a, b):
    _, _, maz, _ = general(a)
    spots = rc.complex_xy({**b.station, "1043": maz})
    require(abs(spots[-1] - b.loc).min() > b.c.CLEARANCE, "Masts overlap")
    loc = spots[np.r_[b.codes, len(spots) - 1]]
    require(np.max(abs(loc[:3] - b.points)) < 0.001, "Point identity")
    _, k = rc.matrix({"1043": maz}, b.geo)
    return loc, k


def projected(a, b, loc, k):
    src = np.empty((*b.geo.agl.shape, 3))
    src[...] = [1.0, 1.0, 0.0]

    def project(h):
        return pp.direct(
            b.geo, a.stage, "2000-01-01T00:00:00Z", a.project, a.native, h, b.base
        )

    base, d0, q0 = project(src)
    require(q0 == read(PARENT / "data/basis-offset.json"), "Changed reference")
    # Apply the same unit response to each coordinate before pressure projection.
    patch = SimpleNamespace(system=(np.eye(1), k), geo=b.geo)
    rows = []
    for unit in np.eye(2):
        v, d, q = project(adjusted(patch, src, unit))
        r = v - base
        residual = np.abs(d - d0)
        rows.append(
            dict(
                probes=rc.paired(probe(b, loc, r)),
                stacks=rc.paired(stack(b, r)),
                peak=float(np.max(residual)),
                mean=float(np.dot(b.base, residual)),
                flux={n: f - q0["flux"][n] for n, f in q["flux"].items()},
                proof=q,
            )
        )
    return dict(control=q0, unit=rows)


def operator(rows):
    live = rc.vectors(np.array([r["probes"] for r in rows])).T
    stack_live = rc.vectors(np.array([r["stacks"] for r in rows])).T
    require(live.shape == (4, 2) and stack_live.shape == (2, 2), "Layout")
    require(
        np.linalg.det(np.stack([live[-1].real, live[-1].imag])) > 0, "Response axes"
    )
    return SimpleNamespace(K=np.eye(2), live=live, sc=stack_live, terms=rows)


def predict(x, u, ops):
    require(u.shape == (4,) and np.all(np.isfinite(u)), "Mast vectors")
    results = {}
    for name, y in targets(x, u[-1]).items():
        w = constrained(ops, u, np.array([3]), np.array([y]), np.array([rc.SIG_V]))
        response = ops.live @ w
        results[name] = (w, u + response, ops.sc @ w)
    return results


def weights(b, t, fn):
    # Rebuild the parent L coefficients. No contemporary reading at the four targets.
    i = b.dates.index(t)
    pv = probe(b, b.loc, fn)
    speed, direction = b.panel["speed"][i], b.panel["bearing"][i]

    def run(s, d):
        eligible = b.eligible & np.isfinite(d) & np.isfinite(s) & (s >= 0.5)
        require(not eligible[b.codes].any(), "Observation leakage")
        donor = np.flatnonzero(eligible)
        uv = meteorological(s, d)[donor]
        which = np.r_[donor, b.codes]
        value = np.r_[uv, rc.vectors(b.panel["L"][i])]
        noise = np.r_[np.full(len(donor), rc.SIG_D), np.full(len(SITES), rc.SIG_V)]
        w = pp.coefficients(b, which, value, noise, pv)
        return w, [list(b.station)[j] for j in donor]

    w, names = run(speed, direction)
    ss = speed.copy()
    dd = direction.copy()
    ss[b.codes] = 47.0
    dd[b.codes] = 180.0
    other, who = run(ss, dd)
    np.testing.assert_array_equal(other, w)
    require(who == names, "Donor criteria changed")
    return w, names


def guards(a, b, k, loc, t, raw, w, u, lagw, changed, increment):
    old = adjusted(b, raw, w)
    new = adjusted(SimpleNamespace(system=(np.eye(1), k), geo=b.geo), old, lagw)

    def calc(q):
        return pp.direct(
            b.geo, a.stage, t.isoformat() + "Z", a.project, a.native, q, b.base
        )

    prev, _, p0 = calc(old)
    after, _, p1 = calc(new)
    err = max(
        np.max(abs(probe(b, loc, prev) - u)),
        np.max(abs(probe(b, loc, after) - changed)),
        np.max(abs((stack(b, after) - stack(b, prev)) - increment)),
    )
    require(err < 1e-5, "Superposition failed")
    return dict(
        before=p0,
        after=p1,
        max_abs_m_s=float(err),
        stack_before=rc.paired(stack(b, prev)),
        stack_after=rc.paired(stack(b, after)),
    )


def balance(r, basis, w, ops, dw):
    # The archived L row carries exact or already conservative divergence bounds.
    # Combine boundary fluxes and bound the perturbation with the triangle inequality.
    term = ops.terms
    f = {
        key: base
        + float(w @ basis[key])
        + float(dw @ np.array([v["flux"][key] for v in term]))
        for key, base in r["raw"]["flux"].items()
    }
    unit = r["projections"]["L"]
    peak = unit["max_abs_div"] + sum(abs(x) * y["peak"] for x, y in zip(dw, term))
    mean = unit["mean_abs_div"] + sum(abs(x) * y["mean"] for x, y in zip(dw, term))
    closure = abs(sum(f.values())) / sum(map(abs, f.values()))
    require(
        abs(f["ground"]) < 1.0e-4
        and closure < 1.0e-8
        and peak < 1.0e-7
        and mean < 1.0e-10,
        "Divergence",
    )
    return [float(peak), float(mean), float(closure)]


def collect(a, old, fresh, table, loc, k, ops, history):
    rows = []
    replay = {}
    bases = table["flux"]
    del table["residual"]
    checks = hashlib.sha256()
    for b, month, folder in ((fresh, 11, "fresh"), (old, 12, "parent")):
        response = np.stack(
            [probe(b, loc, v[:, :, None, :]) for v in table["velocity"]], axis=1
        )
        feed = rc.forcing(a.cache, b.geo, b.c, b.register)
        next(feed)
        for i, t in enumerate(b.dates):
            if t.month != month or t not in history:
                continue
            key = t.strftime("%Y%m%d-%H")
            r = read(a.stage / folder / (key + ".json"))
            require(
                r["utc"] == t.isoformat() + "Z"
                and not set(r["used"]).intersection(LABELS),
                "Clock or donor",
            )
            raw, sources = feed.send(t)
            require(sources == r["sources"], "ICON version changed")
            w, donors = weights(b, t, raw)
            require(donors == r["used"], "Weight support")
            local = rc.vectors(np.array(r["methods"]["L"]))
            plain = rc.vectors(np.array(r["methods"]["P"]))
            np.testing.assert_allclose(local, plain + response @ w, atol=1.0e-8, rtol=0)
            last = past(history, t)
            predictions = predict(last, local, ops)
            hostile = dict(history)
            hostile[t] = np.array([47.0, 180.0])
            for name, (u, v, x) in predict(past(hostile, t), local, ops).items():
                for x1, x2 in zip((u, v, x), predictions[name], strict=True):
                    np.testing.assert_array_equal(x1, x2)
            bounds = {
                name: balance(r, bases, w, ops, v[0]) for name, v in predictions.items()
            }
            if key in REPLAY:
                replay[key] = guards(
                    a, b, k, loc, t, raw, w, local, *predictions["lag"]
                )
                print("Verified", key, replay[key]["max_abs_m_s"], flush=True)
            checks.update(encode(r))
            speeds = np.r_[b.panel["speed"][i, b.codes], history[t][0]]
            azimuth = np.r_[b.panel["bearing"][i, b.codes], history[t][1]]
            previous = np.r_[b.panel["previous_speed"][i], last[0, 0]]
            rows.append(
                dict(
                    time=t,
                    observed=speeds,
                    angle=azimuth,
                    previous=previous,
                    methods=dict(
                        L=local, **{n: v for n, (_, v, _) in predictions.items()}
                    ),
                    shift={n: abs(x) for n, (_, _, x) in predictions.items()},
                    bounds=bounds,
                )
            )
        feed.close()
    require(len(rows) == 431 and set(REPLAY) == set(replay), "Incomplete comparison")
    return rows, replay, checks.hexdigest()


def validate(rows):
    ledger = next(
        z
        for z in (PARENT.parent / "continuous", PARENT.parent / "Continuous")
        if z.is_dir()
    )
    source = read(ledger / "data/wind-check.json")
    for j, key in enumerate(LABELS):
        a = [r for r in rows if r["time"].month == 12 and 3 <= r["time"].day <= 8]
        s = np.array([r["observed"][j] for r in a])
        x = np.array([abs(r["methods"]["L"][j]) for r in a])
        admit = source["primary"][key] if j < 3 else source["mazzucca"]["blocks"]
        p = admit["all"]["scores"]["L"]
        require(
            len(a) == 144 and abs(s.mean() - p["obs"]) < 1e-8,
            "Mazzucca or network shifted",
        )
        require(
            abs(x.mean() - p["calc"]) < 1.0e-6
            and abs(abs(x - s).sum() / s.sum() - p["nmae"]) < 1.0e-6,
            "Field has changed",
        )
        require(
            np.sum((x < 0.5) & (s < 0.5)) == p["hits"] and np.sum(s < 0.5) == p["calm"],
            "Threshold",
        )


def configuration():
    p = pd.args()
    p.add_argument("--snapshot", type=Path)
    p.add_argument("--write", action="store_true")
    p.add_argument("--build", action="store_true")
    return p.parse_args()


def run(a):
    install(a.project)
    history = get(a)
    old, fresh, table = controls(a)
    loc, k = setup(a, old)
    path = OUT / "operator.json"
    if a.build:
        new = projected(a, old, loc, k)
        if a.write:
            save(path, new)
        require(new == read(path), "Altered pressure response")
    ops = operator(read(path)["unit"])
    rows, proof, receipt = collect(a, old, fresh, table, loc, k, ops, history)
    validate(rows)

    def packed(m):
        return {
            k: (None if not np.isfinite(x) else float(x)) for k, x in zip(LABELS, m)
        }

    checks = hashlib.sha256()
    for row in rows:
        rec = dict(
            utc=row["time"].isoformat(),
            obs=packed(row["observed"]),
            angles=packed(row["angle"]),
            previous=packed(row["previous"]),
            methods={k: rc.paired(v) for k, v in row["methods"].items()},
            bounds=row["bounds"],
            shift={k: v.tolist() for k, v in row["shift"].items()},
        )
        checks.update(encode(rec))
    proof = dict(
        control=proof,
        parent=receipt,
        new=checks.hexdigest(),
        maxima={
            k: np.max([r["bounds"][k] for r in rows], axis=0).tolist()
            for k in rows[0]["bounds"]
        },
        n=len(rows),
    )
    dst = OUT / "validation.json"
    if a.write:
        save(dst, proof)
    require(proof == read(dst), "Audit changed")
    print("Validated", len(rows), flush=True)
    import summarize_mast

    summarize_mast.publish(a, rows, LABELS)


if __name__ == "__main__":
    run(configuration())
