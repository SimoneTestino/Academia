"""Station-space transfer using the full pressure response, with independent native checks."""

import hashlib
import shutil
from types import SimpleNamespace

import numpy as np
from periods import PARENT, args, dates

# isort: split
import projection_panel as pp
from geographical import general, sampled
from panel import SITES, read, require, save
from reconstruct import LAGL, SIG_B, SIG_D, SIG_V, complex_xy, forcing, paired, vectors
from score import meteorological


def array_sig(x):
    return hashlib.sha256(np.asarray(x, dtype="<f8").tobytes()).hexdigest()


def observations(b, table, a):
    _, _, maz, _ = general(a)
    spots = complex_xy({**b.station, "1043": maz})
    require(abs(spots[-1] - b.loc).min() > b.c.CLEARANCE, "Independent check lost")
    rot = np.array([b.c.rotation(*b.c.TO_MAP.transform(z.real, z.imag)) for z in spots])

    def at(v):
        return sampled(b, spots, v, rot)

    k, A = b.system
    require(
        table["names"] == [s + "-" + d for s in b.station for d in ("E", "N")],
        "Basis order",
    )
    U = np.stack([at(v) for v in table["velocity"]], axis=1)
    # Each vector in U gives the projected east/north signal of one unit coefficient.
    raw = b.geo.grid_rotation * np.exp(-np.maximum(b.geo.agl[..., 0] - 10.0, 0) / LAGL)
    raw_operator = []
    for j in range(len(k)):
        z = A[..., j] * raw
        response = at(np.stack((z.real, z.imag), axis=-1))
        raw_operator.extend([response, 1j * response])
    B = np.stack(raw_operator, axis=1)
    gram = np.kron(k, np.eye(2))
    require(np.max(np.abs(gram - gram.T)) < 1.0e-12, "Not a covariance")
    return SimpleNamespace(at=at, live=U, initial=B, K=gram, spots=spots)


def constrained(ops, u, idx, target, noise):
    # J = sum_i |M_i w - (target_i - U_i)|² / variance_i + w' K w / SIG_B²
    # M has already undergone the finite-volume pressure projection.
    M = ops.live[idx, :]
    G = np.stack([M.real, M.imag], axis=1).reshape(2 * len(idx), -1)
    rhs = target - u[idx]
    y = np.column_stack([rhs.real, rhs.imag]).ravel()
    sigma = np.repeat(noise, 2)
    B = G / sigma[:, None]
    C = y / sigma
    d = B.T @ B + ops.K / SIG_B**2
    w = np.linalg.solve(d, B.T @ C)
    np.testing.assert_allclose(d @ w, B.T @ C, atol=1.0e-8)
    cost = lambda x: np.sum((B @ x - C) ** 2) + (x @ ops.K @ x) / SIG_B**2
    require(cost(w) <= np.dot(C, C) + 1.0e-8, "Optimisation failed")
    return w


def adjusted(b, raw, w):
    a = b.system[1]
    g = b.geo
    cell = (a @ (w[::2] + 1j * w[1::2])) * g.grid_rotation
    perturbation = cell[..., None] * np.exp(-np.maximum(g.agl - 10.0, 0) / LAGL)
    out = raw.copy()
    out[..., 0] += perturbation.real
    out[..., 1] += perturbation.imag
    return out


def matched(b, i, pv, u, ops):
    s = b.panel["speed"][i]
    d = b.panel["bearing"][i]
    take = b.eligible & np.isfinite(d) & (s >= b.c.CALM) & np.isfinite(s)
    r = np.flatnonzero(take)
    require(not set(r) & set(b.codes) and len(r) > 0, "Current wind contamination")
    uv = meteorological(s, d)[r]
    sigma = np.full(len(r), SIG_D)
    rows = []
    reasons = []
    for name in ("S", "H", "L"):
        if name == "S":
            idx, target, noise = r, uv, sigma
        else:
            idx = np.r_[r, b.codes]
            target = np.r_[uv, vectors(b.panel[name][i])]
            noise = np.r_[sigma, np.full(len(SITES), SIG_V)]
        w = pp.coefficients(b, idx, target, noise, pv[:-1])
        x = constrained(ops, u, idx, target, noise)
        rows.extend([w, x])
        reasons.extend([name, name + "_post"])
    return reasons, np.stack(rows), [list(b.station)[j] for j in r]


def process(a, b, ops, T, i, geo_saved, feed, test):
    t = b.dates[i]
    utc = t.isoformat() + "Z"
    key = t.strftime("%Y%m%d-%H") + ".json"
    path = a.stage / ("fresh" if test else "parent") / key
    path.parent.mkdir(exist_ok=True, parents=True)
    if path.exists() and not a.repeat:
        require(read(path)["utc"] == utc, "Wrong stored record")
        return
    if test:
        if a.ready and not pp.ready(a.cache, t):
            return
        raw, tags = feed.send(t)
        v, d, proof = pp.direct(b.geo, a.stage, utc, a.project, a.native, raw, b.base)
        vec0, vec = ops.at(raw[:, :, 0, :2]), ops.at(v[:, :, 0, :2])
    else:
        if a.ready and not geo_saved.exists():
            return
        Z = read(geo_saved)
        require(Z["utc"] == utc, "Stored projection shifted")
        proof = Z["projection"]
        tags = Z["sources"]
        pair = np.array([Z["stations"][z][:2] for z in [*b.station, "1043"]])
        vec0, vec = vectors(pair).T
    names, weights, used = matched(b, i, vec0, vec, ops)
    selection = np.r_[b.codes, len(vec0) - 1]
    result = {"P": paired(vec[selection]), "input": paired(vec0[selection])}
    oname = ops.live[selection]
    alt0 = ops.initial[selection]
    audit = {}
    for name, w in zip(names, weights, strict=True):
        before = vec0[selection] + alt0 @ w
        after = vec[selection] + oname @ w
        result[name] = paired(after)
        result["input_" + name] = paired(before)
    # On the older panel we have the exact divergence norms of each baseline
    # field and the cellwise basis response, but no retained cellwise baseline.
    # Use conservative triangle bounds there, never a zero substitution.
    if test:
        div = weights @ T["residual"] + d
        for nm, w, x in zip(names, weights, div, strict=True):
            flux = {
                k: f + float(np.dot(w, T["flux"][k])) for k, f in proof["flux"].items()
            }
            audit[nm] = pp.closure(x, b.base, flux)
            if i % 72 in (0, 36, 71) and nm.endswith("_post"):
                field = adjusted(b, raw, w)
                np.testing.assert_allclose(
                    ops.at(field[:, :, 0, :2])[selection],
                    vectors(np.asarray(result["input_" + nm])),
                    atol=1.0e-10,
                )
                native, _, direct = pp.direct(
                    b.geo, a.stage, utc, a.project, a.native, field, b.base
                )
                computed = ops.at(native[:, :, 0, :2])
                err = float(abs(computed - (vec + ops.live @ w)).max())
                ground = v[:, :, 0, :2] + np.tensordot(w, T["velocity"], axes=(0, 0))
                max_cell = float(abs(ground - native[:, :, 0, :2]).max())
                require(max_cell < 1.0e-5 and err < 1.0e-5, "Failure of superposition")
                audit[nm]["direct"] = dict(
                    max_error_m_s=err, all_surface=max_cell, reference=direct
                )
    else:
        prior = read(a.stage.parent / "evaluation" / key)
        require(
            prior["utc"] == utc and proof["hashes"] == prior["cases"]["P"]["hashes"],
            "Carrier changed",
        )
        for name, w in zip(names, weights, strict=True):
            if not name.endswith("_post"):
                old = prior["cases"][name]
                require(old["used"] == used, "Donor change")
                np.testing.assert_allclose(
                    result[name][:3], old["after"]["stations"], atol=1.0e-9
                )
                np.testing.assert_allclose(
                    result["input_" + name][:3], old["before"]["stations"], atol=1.0e-9
                )
                np.testing.assert_allclose(
                    result[name][-1],
                    Z["stations"]["1043"][("S", "H", "L").index(name) + 2],
                    atol=1.0e-9,
                )
            # Absolute bound per cell using the largest possible baseline divergence.
            dz = abs(w @ T["residual"])
            flux = {
                k: f + float(np.dot(w, T["flux"][k])) for k, f in proof["flux"].items()
            }
            rough = pp.closure(dz, b.base, flux)
            rough["max_abs_div"] += proof["max_abs_div"]
            rough["mean_abs_div"] += proof["mean_abs_div"]
            require(
                rough["max_abs_div"] < 1.0e-7 and rough["mean_abs_div"] < 1.0e-10,
                "Bound not satisfied",
            )
            audit[name] = rough
    out = dict(
        utc=utc,
        sha=array_sig(weights),
        used=used,
        raw=proof,
        methods=result,
        projections=audit,
        sources=tags,
    )
    if path.exists():
        require(out == read(path), "Repeat mismatch")
    save(path, out)
    if test or i % 48 == 0:
        print("Test" if test else "Audit", utc, flush=True)


def main(a):
    parent = SimpleNamespace(
        data=PARENT / "data", stage=a.stage.parent, native=a.native, project=a.project
    )
    test = not a.parent
    if test:
        b = pp.prepare(a, dates())
    else:
        b = pp.prepare(parent)
    table = pp.load_basis(parent)
    ops = observations(b, table, a)
    require(
        np.max(np.abs(ops.live[b.codes] - vectors(table["stations"]).T)) < 1.0e-10,
        "Station operator",
    )
    feed = forcing(a.cache, b.geo, b.c, b.register) if test else None
    if test:
        next(feed)
    for i, t in enumerate(b.dates[: a.limit]):
        require(shutil.disk_usage(a.stage).free > 4300000000, "Preserve solver scratch")
        geo_saved = parent.stage / "geography" / (t.strftime("%Y%m%d-%H") + ".json")
        process(a, b, ops, table, i, geo_saved, feed, test)


if __name__ == "__main__":
    p = args()
    p.add_argument("--parent", action="store_true")
    p.add_argument("--ready", action="store_true")
    p.add_argument("--repeat", action="store_true")
    p.add_argument("--limit", type=int)
    main(p.parse_args())
