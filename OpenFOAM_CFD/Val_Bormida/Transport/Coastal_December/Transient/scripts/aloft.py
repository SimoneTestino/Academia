"""Extend the pinned meteorology with upper wind levels and thermodynamic profiles.

The original lower 4.5 km winds from profiles.py are verified entirely, retained
unchanged and reused. The optional upper-domain experiment never extrapolates
past the highest downloaded mass level.
"""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

import h5py
import numpy as np
from profiles import ranges


def verify(record, target):
    sig = hashlib.sha256()
    with np.load(target) as f:
        for k in ("utc", "etag"):
            if str(f[k]) != record[k]:
                raise ValueError("Archive date or source mismatch")
        if (
            f["z"].shape[1:] != (32, 30)
            or f["z"][-1].min() < 9200
            or np.diff(f["z"], axis=0).min() <= 0
        ):
            raise ValueError("Insufficient upper levels")
        for k in sorted(f.files):
            if f[k].dtype.kind == "f":
                a = f[k].astype("<f8")
                if not np.isfinite(a).all():
                    raise ValueError(f"{k} non-finite")
                sig.update(k.encode() + b" " + a.tobytes())
        return dict(
            utc=record["utc"],
            arrays_sha256=sig.hexdigest(),
            original_sha256=record["arrays_sha256"],
            nlev=len(f["z"]),
            pbl=int(f["bl"]),
            min_upper_m=float(f["z"][-1].min()),
        )


def collect(record, src, target, bounds, *, opener=ranges):
    from hourly import RemoteNC

    i0, i1, j0, j1 = bounds
    with np.load(src) as orig, opener(record["url"], RemoteNC) as remote:
        if (remote.etag, remote.size) != (record["etag"], record["bytes"]):
            raise ValueError("Different WRF object")
        with h5py.File(remote) as f:
            if f["Times"][0].tobytes().decode() != record["utc"][:-1].replace("T", "_"):
                raise ValueError("Wrong WRF time")
            if f.attrs["SIMULATION_START_DATE"].decode() != record["init"]:
                raise ValueError("Unexpected cycle")
            bl = int(f.attrs["BL_PBL_PHYSICS"].item())
            if bl != 1:
                raise ValueError("Check boundary-layer physics")

            def cube(k):
                return f[k][0, :, j0:j1, i0:i1].astype(float)

            def plane(k):
                return f[k][0, j0:j1, i0:i1].astype(float)

            zf = (cube("PH") + cube("PHB")) / 9.81 - orig["hgt"]
            z = 0.5 * (zf[1:] + zf[:-1])
            n = 1 + int(np.flatnonzero(z.min(axis=(1, 2)) > 9200)[0])
            m = len(orig["z"])
            np.testing.assert_array_equal(z[:m], orig["z"])
            s, c = plane("SINALPHA"), plane("COSALPHA")
            a = f["U"][0, :, j0:j1, i0 : i1 + 1].astype(float)
            b = f["V"][0, :, j0 : j1 + 1, i0:i1].astype(float)
            ug = 0.5 * (a[..., 1:] + a[..., :-1])
            vg = 0.5 * (b[:, 1:] + b[:, :-1])
            u, v = ug * c - vg * s, vg * c + ug * s
            w = cube("W")
            for k, arr in (("u", u), ("v", v), ("w_face", w)):
                np.testing.assert_array_equal(arr[: len(orig[k])], orig[k])
            np.testing.assert_array_equal(plane("PBLH"), orig["PBLH"])
            d = dict(
                z=z[:n],
                u_upper=u[m:n],
                v_upper=v[m:n],
                w_face_upper=w[m + 1 : n + 1],
                z_face_upper=zf[m + 1 : n + 1],
                theta=cube("T")[:n] + 300,
                vapor=cube("QVAPOR")[:n],
                cloud=cube("QCLOUD")[:n],
                ice=cube("QICE")[:n],
                q2=plane("Q2"),
                qfx=plane("QFX"),
                bl=bl,
                utc=record["utc"],
                etag=record["etag"],
            )
    if d["theta"].min() < 150 or d["theta"].max() > 600:
        raise ValueError("Potential temperature outside bounds")
    tmp = target.with_suffix(".tmp.npz")
    np.savez_compressed(tmp, **d)
    verify(record, tmp)
    tmp.replace(target)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("project", "profiles", "cache", "data"):
        p.add_argument(name, type=Path)
    args = p.parse_args()
    args.cache.mkdir(exist_ok=True, parents=True)
    sys.path.insert(0, str(args.project / "Transport/Coastal_December/WRF/scripts"))
    q = json.loads((args.data / "profiles.json").read_bytes())
    all_rows = []
    for record in sorted(q["hours"], key=lambda x: ("-08T" not in x["utc"], x["utc"])):
        key = record["file"]
        dest = args.cache / key
        if not dest.exists():
            for n in range(3):
                try:
                    collect(
                        record, args.profiles / key, dest, q["crop_native_ij_exclusive"]
                    )
                    break
                except (OSError, subprocess.CalledProcessError):
                    if n >= 2:
                        raise
                    time.sleep(2**n)
        row = verify(record, dest)
        print(row["utc"], row["nlev"], round(row["min_upper_m"]), flush=True)
        all_rows.append(row)
    q["hours"] = sorted(all_rows, key=lambda r: r["utc"])
    (args.data / "aloft.json").write_text(
        json.dumps(q, indent=2, ensure_ascii=False) + "\n"
    )
