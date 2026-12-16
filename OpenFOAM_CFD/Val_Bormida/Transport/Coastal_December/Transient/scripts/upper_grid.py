"""Raise the lid by appending flat cells. Keep all original cell faces through 4 km."""

from pathlib import Path
import argparse
import shutil
import sys
import tempfile

import numpy as np

LIDS = (4700, 5600, 6700, 8000)
N0 = 13
N1 = N0 + len(LIDS)


def registry(rr):
    rr.NZ = N1
    rr.N = rr.NX * rr.NY * rr.NZ


def build(project, work, output):
    import wind_sequence as w

    cc, rr, c, base = w.setup(project, work)
    from diagnostics import field

    sys.path.insert(0, str(project / "scripts"))
    import solve

    original = work / "wind-5"
    output.mkdir(exist_ok=True, parents=True)
    reference = field((original / "0/V").read_text(), "internalField", rr.N)[base.ids]
    original_c, _ = rr.grid(original)
    registry(rr)
    if (output / "wind-5").exists():
        c.Geometry(output, output)
        print("Checked existing mesh", rr.N)
        return
    with tempfile.TemporaryDirectory(dir=output) as temp:
        t = Path(temp)
        case = t / "wind-5"
        (case / "0").mkdir(parents=True)
        (case / "constant").mkdir()
        shutil.copytree(original / "system", case / "system")
        for f in ("transportProperties", "turbulenceProperties"):
            shutil.copyfile(original / "constant" / f, case / "constant" / f)
        bm = case / "system/blockMeshDict"
        s = bm.read_text()
        assert s.count("(121 130 13)") == 1
        bm.write_text(s.replace("(121 130 13)", f"(121 130 {N1})"))
        with np.load(original / "mesh_input.npz") as mesh:
            g = mesh["ground_m"]
            levels = mesh["levels_m"]
        assert levels.shape == (14, 131, 122)
        np.testing.assert_allclose(levels[-1], 4000.0, atol=1e-8, rtol=0.0)
        levels = np.concatenate(
            (levels, np.array(LIDS)[:, None, None] + np.zeros_like(g))
        )
        np.savez_compressed(case / "mesh_input.npz", ground_m=g, levels_m=levels)
        cfg = rr.read(original / "input.json")
        cfg["grid"][-1] = N1
        cfg["lid_absolute_m"] = LIDS[-1]
        cfg["extension_msl_m"] = LIDS
        rr.save(case / "input.json", cfg)
        solve.native(case, ["blockMesh"])
        p = case / "constant/polyMesh/points"

        def transform(m):
            x, y, z = map(float, m.groups())
            i, j, k = round(x / 1000), round(y / 1000), round(z * N1)
            assert abs(z * N1 - k) < 1e-4 and x == 1000 * i and y == 1000 * j
            return f"({x} {y} {levels[k, j, i]:.8f})"

        s, n = solve.VEC.subn(transform, p.read_text())
        assert n == 122 * 131 * (N1 + 1)
        p.write_text(s)
        solve.native(case, ["checkMesh"])
        if "Mesh OK." not in (case / "log.checkMesh").read_text():
            raise ValueError("Check extended upper layers")
        for f in ("writeCellCentres", "writeCellVolumes"):
            solve.native(case, ["postProcess", "-func", f, "-time", "0"])
        rr.write_mesh(case, t / "data")
        new_c, ids = rr.grid(case)
        vol = field((case / "0/V").read_text(), "internalField", rr.N)[ids]
        np.testing.assert_array_equal(new_c[:, :, :N0], original_c)
        np.testing.assert_array_equal(vol[:, :, :N0], reference)
        np.testing.assert_allclose(
            vol[:, :, N0:] / 1e6,
            np.broadcast_to(np.diff([4000, *LIDS]), vol[:, :, N0:].shape),
        )
        check = rr.read(t / "data/mesh-check.json")
        check.update(
            unchanged_centres_and_volumes=int(reference.size),
            additional_levels_msl_m=LIDS,
        )
        rr.save(t / "data/mesh-check.json", check)
        case.rename(output / "wind-5")
        (t / "data").rename(output / "data")
    print(
        "New mesh:",
        rr.N,
        "cells. Identical original volumes and coordinates:",
        reference.size,
    )


def geometry(condition, rr, native):
    from diagnostics import native_centres

    class GeometryUpper(condition.Geometry):
        def read(self, path):
            result = native_centres(path, rr.N)[self.ids]
            if result.shape != (130, 121, N1, 3) or not np.isfinite(result).all():
                raise ValueError(f"Bad extended field {path.name}")
            return result

    registry(rr)
    return GeometryUpper(native, native)


def extend(record, base, extra, combined, proof):
    from aloft import verify

    if verify(record, extra) != proof:
        raise ValueError("Upper source fields failed content verification")
    with np.load(base) as src, np.load(extra) as upper:
        content = {k: src[k] for k in src.files}
        np.testing.assert_array_equal(src["z"], upper["z"][: len(src["z"])])
        for k in ("u", "v", "w_face", "z_face"):
            content[k] = np.concatenate((src[k], upper[k + "_upper"]))
        content["z"] = upper["z"]
        if content["z_face"][-1].min() < 9000:
            raise ValueError("Insufficient vertical coverage")
        np.savez(combined, **content)
    return combined


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for mesh checks")
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("project", "work", "output"):
        p.add_argument(k, type=lambda x: Path(x).resolve())
    args = p.parse_args()
    build(args.project, args.work, args.output)
