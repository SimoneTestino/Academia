"""Read the same WRF digital objects as the surface study, now above the surface too.

Retain the 30 by 32 geographic subset, not the full meteorological grids.
Remote range requests are pinned to an entity tag. Never substitute another run.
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


def checksum(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def hours():
    for day, centre in ((5, 8), (8, 11)):
        for hour in range(centre - 6, centre + 7):
            yield day, hour, f"2026-12-{day:02d}T{hour:02d}:00:00Z"


def ranges(url, reader):
    class LargeBlocks(reader):
        def readinto(self, buf):
            size = min(len(buf), self.size - self.position)
            if size < 262144:
                return super().readinto(buf)
            # HDF5 asks for one compressed chunk at a time.
            data = subprocess.check_output(
                [
                    "curl",
                    "-fsS",
                    "--retry",
                    "3",
                    "--max-time",
                    "75",
                    "--range",
                    f"{self.position}-{self.position + size - 1}",
                    "-H",
                    "If-Match: " + self.etag,
                    self.url,
                ]
            )
            if len(data) != size:
                raise IOError("Truncated or unbounded response")
            buf[:size] = data
            self.position += size
            return size

    return LargeBlocks(url)


def collect(row, surface, root, target, *, opener=ranges):
    from hourly import RemoteNC, CRS

    meta = json.loads((root / "source-5.json").read_text())
    i0, i1, j0, j1 = meta["crop_native_ij_exclusive"]
    utc = row["utc"]
    with opener(row["url"], RemoteNC) as remote, np.load(root / "native-5.npz") as grid:
        if remote.etag != row["etag"] or remote.size != row["bytes"]:
            raise ValueError(f"{utc}: source object has changed")
        with h5py.File(remote) as f:
            if f["Times"][0].tobytes().decode() != utc[:-1].replace("T", "_"):
                raise ValueError("Wrong WRF time")
            if f.attrs["SIMULATION_START_DATE"].decode() != row["init"]:
                raise ValueError("Unexpected WRF initialization")

            def plane(name):
                return f[name][0, j0:j1, i0:i1].astype(float)

            def cube(name):
                return f[name][0, :, j0:j1, i0:i1].astype(float)

            x, y = CRS.transform(plane("XLONG"), plane("XLAT"))
            for k, v in (("x_m", x), ("y_m", y), ("hgt", plane("HGT"))):
                np.testing.assert_allclose(v, grid[k], atol=0.1, rtol=0)
            c, s = plane("COSALPHA"), plane("SINALPHA")
            np.testing.assert_allclose(c * c + s * s, 1, atol=3e-7)
            u10, v10 = plane("U10"), plane("V10")
            surface_wind = np.stack((u10 * c - v10 * s, v10 * c + u10 * s))
            np.testing.assert_allclose(surface_wind, surface, atol=2e-6, rtol=1e-7)
            a = f["U"][0, :, j0:j1, i0 : i1 + 1].astype(float)
            b = f["V"][0, :, j0 : j1 + 1, i0:i1].astype(float)
            ug = (a[..., :-1] + a[..., 1:]) * 0.5
            vg = (b[:, :-1] + b[:, 1:]) * 0.5
            zf = (cube("PH") + cube("PHB")) / 9.81 - grid["hgt"]
            np.testing.assert_allclose(zf[0], 0, atol=0.1)
            z = (zf[1:] + zf[:-1]) * 0.5
            if (np.diff(zf, axis=0) <= 0).any() or z[-1].min() < 4500:
                raise ValueError("Bad vertical levels")
            n = int(np.nonzero(z.min(axis=(1, 2)) > 4500)[0][0]) + 1
            out = dict(
                x_m=x,
                y_m=y,
                hgt=grid["hgt"],
                utc=utc,
                z=z[:n],
                z_face=zf[: n + 1],
                u=(ug * c - vg * s)[:n],
                v=(vg * c + ug * s)[:n],
                w_face=cube("W")[: n + 1],
                u10=surface_wind[0],
                v10=surface_wind[1],
            )
            for k in ("PBLH", "UST", "HFX", "T2", "PSFC", "LANDMASK"):
                if k in f:
                    out[k] = plane(k)
            if not all(np.isfinite(v).all() for k, v in out.items() if k != "utc"):
                raise ValueError("Incomplete profile")
    if utc in ("2026-12-05T08:00:00Z", "2026-12-08T11:00:00Z"):
        with np.load(root / f"native-{int(utc[8:10])}.npz") as baseline:
            for k in ("u", "v", "w_face", "z", "z_face", "u10", "v10"):
                np.testing.assert_allclose(baseline[k], out[k], atol=1e-10, rtol=0)
    # Lossless copies allow an exact check against the two earlier control fields.
    stage = target.with_suffix(".tmp.npz")
    np.savez_compressed(stage, **out, etag=row["etag"], source=row["url"])
    stage.replace(target)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("project", type=Path)
    parser.add_argument("cache", type=Path)
    parser.add_argument("data", type=Path)
    args = parser.parse_args()
    wrf = args.project.resolve() / "Transport/Coastal_December/WRF"
    sys.path.insert(0, str(wrf / "scripts"))
    root = wrf / "data"
    args.cache.mkdir(parents=True, exist_ok=True)
    args.data.mkdir(parents=True, exist_ok=True)
    refs = {r["utc"]: r for r in json.loads((root / "hourly-input.json").read_text())}
    receipts = []
    with np.load(root / "surface-series.npz") as z:
        winds = dict(zip(z["utc"], z["wind"], strict=True))
    for day, hour, utc in sorted(
        hours(), key=lambda x: (x[1] != {5: 8, 8: 11}[x[0]], x[2])
    ):
        target = args.cache / f"{day:02d}-{hour:02d}.npz"
        row = refs[utc]
        if not target.exists():
            for n in range(3):
                try:
                    collect(row, winds[utc], root, target)
                    break
                except (OSError, subprocess.CalledProcessError):
                    if n == 2:
                        raise
                    time.sleep(2**n)
        with np.load(target) as o:
            if (
                str(o["utc"]) != utc
                or str(o["etag"]) != row["etag"]
                or str(o["source"]) != row["url"]
            ):
                raise ValueError(f"Stale cache: {target.name}")
            np.testing.assert_allclose(
                [o["u10"], o["v10"]], winds[utc], atol=2e-6, rtol=1e-7
            )
            # Portable checksum on numerical arrays avoids dependence on ZIP library version.
            fingerprint = hashlib.sha256()
            for k in sorted(o.files):
                if o[k].dtype.kind == "f":
                    fingerprint.update(k.encode() + b" " + o[k].astype("<f8").tobytes())
            print(utc, target.name, list(o.files), flush=True)
        receipts.append(
            {
                **{k: row[k] for k in ("utc", "url", "init", "bytes", "etag")},
                "file": target.name,
                "arrays_sha256": fingerprint.hexdigest(),
            }
        )
    record = dict(
        provider="Università degli Studi di Napoli Parthenope, WRF d02, IODL 2.0",
        crop_native_ij_exclusive=[76, 106, 212, 244],
        hours=sorted(receipts, key=lambda r: r["utc"]),
    )
    (args.data / "profiles.json").write_text(
        json.dumps(record, ensure_ascii=False, indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
