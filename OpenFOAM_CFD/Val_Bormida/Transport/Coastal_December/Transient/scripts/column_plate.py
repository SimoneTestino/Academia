"""Compact native fields underlying the report plate. Units are s per column."""

from pathlib import Path
import argparse
import hashlib
import json
import numpy as np


def material(data, native):
    bundle = {}
    path = data / "columns.npz"
    if not native and not path.is_file():
        raise FileNotFoundError("Run --native after solving for the first time.")
    for day, h in ((5, 13), (8, 16)):
        for site in ("ferrania", "cengio"):
            name = f"{day}-{site}-tag-60"
            record = json.loads((data / "runs" / f"{name}.json").read_bytes())["hours"][
                -1
            ]
            assert record["utc"] == f"2026-12-{day:02d}T{h}:00:00Z"
            if native:
                source = native / name / f"{day:02d}-{h}.npz"
                if (
                    hashlib.sha256(source.read_bytes()).hexdigest()
                    != record["output_sha256"]
                ):
                    raise ValueError(
                        f"Native field failed the registered digest, {name}"
                    )
                with np.load(source) as src:
                    bundle[name] = src["end"]
            else:
                with np.load(path) as src:
                    bundle[name] = src[name]
            x = bundle[name]
            assert x.shape == (130, 121) and np.isfinite(x).all()
            assert (
                abs(float(x.astype(float).sum()) / record["budget"]["final_s"] - 1)
                < 1.0e-7
            )
            assert -x[x < 0].sum() / x.sum() < 1.0e-6
    if native:
        np.savez_compressed(path, **bundle)
    print("Final columns checked", hashlib.sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--data", type=Path, default=Path(__file__).resolve().parents[1] / "data"
    )
    p.add_argument("--native", type=Path)
    a = p.parse_args()
    material(a.data, a.native)
