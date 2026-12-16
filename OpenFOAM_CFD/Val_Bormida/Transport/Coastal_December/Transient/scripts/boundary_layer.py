"""Hourly local mixing diagnostic. Not the YSU implementation or a replacement for WRF."""

import argparse
import hashlib
from pathlib import Path
import numpy as np
from wind_sequence import CENTRES, setup, stamp
from aloft import verify

G = 9.81
KAPPA = 0.4
BACKGROUND = 0.1


def calculate(d):
    """Native WRF mass levels. Surface flux sign is positive into the air."""
    z = d["z"]
    dz = np.diff(d["z_face"], axis=0)
    if (
        z.shape != dz.shape
        or np.min(dz) <= 0
        or (d["UST"] < 0).any()
        or (d["PBLH"] < 0).any()
    ):
        raise ValueError("Invalid atmospheric layer geometry")
    h = np.maximum(0.01, d["PBLH"])
    u = np.maximum(0.001, d["UST"])
    tv = d["T2"] * (1 + 0.61 * d["q2"])
    rho = d["PSFC"] / (287.05 * tv)
    f = (d["HFX"] * (1 + 0.61 * d["q2"]) / 1005.0 + 0.61 * d["T2"] * d["qfx"]) / rho
    buoy = G * f / tv
    linv = -KAPPA * buoy / u**3
    # Surface stability and height above the local surface are independent of tracer results.
    wplus = np.cbrt(u**3 + 8 * KAPPA * np.maximum(buoy, 0) * z)
    wminus = np.maximum(0.001, u / (1 + 5 * z * np.maximum(linv, 0)))
    ws = np.where(buoy > 0, wplus, wminus)
    kb = KAPPA * ws * z * np.maximum(0, 1 - z / h) ** 2
    # Shear and virtual potential temperature above the diagnosed mixing height.
    theta = d["theta"] * (
        1
        + 0.61 * np.maximum(0, d["vapor"])
        - np.maximum(0, d["cloud"])
        - np.maximum(0, d["ice"])
    )

    def gradient(a):
        return np.gradient(a, axis=0) / np.gradient(z, axis=0)

    s2 = gradient(d["u"]) ** 2 + gradient(d["v"]) ** 2
    ri = np.clip(G * gradient(theta) / (theta * (s2 + 1e-9)), -100, 100)
    cap = np.minimum(dz, np.clip(0.1 * dz, 30, 300))
    length = KAPPA * z * cap / (KAPPA * z + cap)
    absneg = np.maximum(-ri, 0)
    pos = np.maximum(ri, 0)
    fac = np.where(
        ri < 0,
        1 + 8 * absneg / (1 + 1.746 * np.sqrt(absneg)),
        np.minimum(4, 1 + 2.1 * pos) / (1 + 5 * pos) ** 2,
    )
    ka = length**2 * np.sqrt(s2) * fac
    km = np.clip(BACKGROUND + np.where(z < h, kb, ka), BACKGROUND, 1000.0)
    if not np.isfinite(km).all():
        raise ValueError("Invalid local diffusivity")
    return km


def direct(z, km, levels):
    nz, ny, nx = z.shape
    p = np.empty((len(levels), ny, nx))
    for j in range(ny):
        for i in range(nx):
            p[:, j, i] = np.interp(levels, z[:, j, i], km[:, j, i], right=np.nan)
    return p


def coefficient(reference, low, aloft, proof, geo):
    import extract

    if verify(reference, aloft) != proof:
        raise ValueError("Upper profiles changed")
    with np.load(low) as f, np.load(aloft) as g:
        h = hashlib.sha256()
        for k in sorted(f.files):
            if f[k].dtype.kind == "f":
                h.update(k.encode() + b" " + f[k].astype("<f8").tobytes())
        if (
            h.hexdigest() != reference["arrays_sha256"]
            or str(f["utc"]) != reference["utc"]
        ):
            raise ValueError("Base profiles changed")
        d = {k: f[k] for k in f.files}
        d.update({k: g[k] for k in g.files})
        for k in ("z_face", "u", "v"):
            d[k] = np.concatenate((f[k], g[k + "_upper"]))
    km = calculate(d)
    levels = np.r_[
        np.arange(0, 101, 10),
        np.arange(120, 501, 20),
        np.arange(550, 1001, 50),
        np.arange(1100, 9001, 100),
    ]
    k = direct(d["z"], km, levels)
    pts = np.column_stack([d["x_m"].ravel(), d["y_m"].ravel()])
    dest = np.column_stack([geo.xy.real.ravel(), geo.xy.imag.ravel()])
    kk = extract.bracket_interpolate(pts, k.reshape(len(levels), -1), dest).T
    zc = geo.agl.reshape(len(dest), -1)
    iz = np.searchsorted(levels, zc)
    if iz.min() < 1 or iz.max() >= len(levels):
        raise ValueError("Requested heights outside supported grid")
    w = (zc - levels[iz - 1]) / (levels[iz] - levels[iz - 1])
    ij = np.arange(len(dest))[:, None]
    return (kk[ij, iz - 1] * (1 - w) + kk[ij, iz] * w).reshape(geo.ids.shape)


def make(a):
    cc, rr, c, base = setup(a.project, a.native)
    import upper_grid

    geo = upper_grid.geometry(c, rr, a.upper)
    np.testing.assert_array_equal(geo.agl[:, :, :13], base.agl)
    a.output.mkdir(exist_ok=True, parents=True)
    records = {r["utc"]: r for r in rr.read(a.data / "profiles.json")["hours"]}
    proof = {r["utc"]: r for r in rr.read(a.data / "aloft.json")["hours"]}
    out = {}
    for day in (8, 5):
        old = None
        for hour in range(CENTRES[day] - 6, CENTRES[day] + 7):
            t = stamp(day, hour)
            rec = records[t]
            km = coefficient(
                rec, a.profiles / rec["file"], a.aloft / rec["file"], proof[t], geo
            )
            if old is not None:
                field = ((km + old) * 0.5).astype("<f4")
                if (
                    not np.isfinite(field).all()
                    or field.min() < 0.0999
                    or field.max() > 1000.00001
                ):
                    raise ValueError("Out of range")
                name = f"{day:02d}-{hour - 1:02d}"
                np.savez_compressed(a.output / (name + ".npz"), km=field)
                out[name] = dict(
                    utc=stamp(day, hour - 1),
                    km_sha256=hashlib.sha256(field.tobytes()).hexdigest(),
                    minimum=float(field.min()),
                    maximum=float(field.max()),
                    median_m2_s=np.median(field, axis=(0, 1)).tolist(),
                )
                print(
                    name,
                    np.round(np.percentile(field, [0, 50, 95, 100]), 5),
                    flush=True,
                )
            old = km
    rr.save(a.data / "mixing.json", out)


def addressing(directory):
    import re

    count, first = {}, {}
    for k, m, n in re.findall(
        r"(west|east|south|north|ground|top)\s*\{[^}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);",
        (directory / "boundary").read_text(),
        re.S,
    ):
        count[k] = int(m)
        first[k] = int(n)
    owner = np.fromstring(
        re.search(r"\n\d+\s*\(([^()]*)\)", (directory / "owner").read_text(), re.S)[1],
        sep=" ",
        dtype=int,
    )
    if len(count) != 6 or len(owner) != max(first[k] + count[k] for k in first):
        raise ValueError("Invalid patch metadata")
    return {k: owner[first[k] : first[k] + count[k]] for k in count}


def write_field(path, geo, key, values, patches=None):
    if (
        values.shape != geo.ids.shape
        or values.min() < 0
        or not np.isfinite(values).all()
    ):
        raise ValueError("Bad scalar distribution")
    vec = np.empty(values.size)
    vec[geo.ids] = values
    dim = {"source": "0 -3 0 0 0 0 0", "nut": "0 2 -1 0 0 0 0"}[key]

    def dump(buf, a):
        buf.write(f"nonuniform List<scalar> {len(a)}(\n")
        buf.write("\n".join("%.15g" % n for n in a))
        buf.write("\n);\n")

    with path.open("x") as f:
        f.write(
            "FoamFile {version 2.0; format ascii; class volScalarField; object "
            + key
            + ";}\n"
        )
        f.write(f"dimensions [{dim}]; internalField ")
        dump(f, vec)
        f.write("boundaryField {\n")
        for patch in ("west", "east", "south", "north", "ground", "top"):
            if patches:
                f.write(patch + " { type calculated; value ")
                dump(f, patches[patch])
                f.write("}\n")
            else:
                f.write(patch + " { type zeroGradient; }\n")
        f.write("}\n")


def patch_extension(native, upper, oldids, ids):
    # A boundary face has exactly one owner on that side. Use the same column,
    # repeating the old uppermost cell at the new lid and along the extension.
    old = addressing(native)
    new = addressing(upper)
    back = np.empty((ids.size, 3), int)
    back[ids] = np.moveaxis(np.indices(ids.shape), 0, -1)
    result = {}
    for k in new:
        y, x, z = back[new[k]].T
        lookup = np.full(oldids.size, -1, int)
        lookup[old[k]] = np.arange(len(old[k]))
        mapped = lookup[oldids[y, x, np.minimum(z, 12)]]
        if np.any(mapped < 0) or len(np.unique(mapped)) != len(old[k]):
            raise ValueError("Original patch could not be preserved")
        result[k] = mapped
    return result


def fields(a, geo, reference):
    """Build restart-independent field adapters. Never write into a linked reference."""
    from diagnostics import field, patches

    base = a.base_geometry.ids
    elev = a.variant in ("pbl_elevated_tag", "elevated_tag")
    local = a.variant in (
        "pbl_elevated_tag",
        "pbl_tag",
        "pbl_fixed_tag",
        "pbl_sc1_tag",
        "pbl_levels_tag",
        "pbl_adaptive_tag",
    )
    if not (elev or local):
        return None
    if local and not a.mixing:
        raise ValueError("Supply the local scalar mixing sequence")
    owner = a.owner
    if elev:
        src = field((reference / "0/source").read_text(), "internalField", base.size)[
            base
        ]
        whole = np.pad(src, ((0, 0), (0, 0), (0, 4)), mode="constant")
        if not local:
            content = (reference / "0/nut").read_text()
            old = field(content, "internalField", base.size)[base]
            km_fix = np.pad(old, ((0, 0), (0, 0), (0, 4)), mode="edge")
            columns = patches(content.split("boundaryField", 1)[1])
            boundaries = {
                k: field(columns[k], "value", int(m.max() + 1))[m]
                for k, m in a.patches.items()
            }

    def install(case, name):
        if elev:
            write_field(case / "0/source", geo, "source", whole)
        if local:
            with np.load(a.mixing / (name + ".npz")) as f:
                k = f["km"]
            digest = hashlib.sha256(k.astype("<f4").tobytes()).hexdigest()
            if digest != a.km_table[name]["km_sha256"]:
                raise ValueError("Mixing table changed")
            km = k[:, :, : geo.ids.shape[2]]
            v = np.empty(geo.ids.size)
            v[geo.ids] = km
            patch = {k: v[idx] for k, idx in owner.items()}
        else:
            km, patch = km_fix, boundaries
        write_field(case / "0/nut", geo, "nut", km, patch)
        return {
            "mixing": "diagnostic" if local else "constant extension",
            "km_min_max": [float(km.min()), float(km.max())],
        }

    return install


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "native", "upper", "profiles", "aloft", "data", "output"):
        p.add_argument(name, type=lambda v: Path(v).resolve())
    make(p.parse_args())
