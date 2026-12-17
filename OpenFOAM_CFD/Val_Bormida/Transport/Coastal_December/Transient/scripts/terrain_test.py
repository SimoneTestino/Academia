"""Matched 500/1000 m projection test with one common, pre-projection wind input."""

import argparse
import gzip
from contextlib import contextmanager
from pathlib import Path
import shutil
import sys
import tempfile

import numpy as np
from scipy.interpolate import RegularGridInterpolator
import wind_sequence as w

WINDOW = [420000, 4885000, 480000, 4945000]
RESOLUTIONS = (1000, 500)


def footprint(base, window):
    """Parent-grid window, using the original 1 km cell addresses."""
    west, south, east, north = window
    i, j = int((west - base.x[0] + 500) // 1000), int((south - base.y[0] + 500) // 1000)
    ni, nj = (east - west) // 1000, (north - south) // 1000
    assert min(i, j) >= 0 and i + ni <= len(base.x) and j + nj <= len(base.y)
    assert (
        base.x[i] == west + 500
        and base.x[i + ni - 1] == east - 500
        and base.y[j] == south + 500
        and base.y[j + nj - 1] == north - 500
    )
    return np.s_[j : j + nj, i : i + ni]


@contextmanager
def grid(rr, dx, window=WINDOW):
    original = (rr.NX, rr.NY, rr.NZ, rr.N, rr.BOUNDS, rr.CELL)
    rr.CELL = dx
    rr.BOUNDS = window
    assert (window[2] - window[0]) == (window[3] - window[1]) and (
        window[2] - window[0]
    ) % dx == 0
    rr.NX = rr.NY = (window[2] - window[0]) // dx
    rr.N = rr.NX * rr.NY * rr.NZ
    try:
        yield
    finally:
        rr.NX, rr.NY, rr.NZ, rr.N, rr.BOUNDS, rr.CELL = original


def setup(rr, c, project, base, native, output, dx):
    file = project / "Geography/Basin_Flow/terrain.npz"
    j, i = (WINDOW[1] - rr.BOUNDS[1]) // 500, (WINDOW[0] - rr.BOUNDS[0]) // 500
    with np.load(file) as r:
        z = r["ground_m"][j : j + 121 : dx // 500, i : i + 121 : dx // 500].astype(
            float
        )
    return mesh(rr, c, project, base, native, output, dx, WINDOW, file, z, 400)


def mesh(rr, c, project, base, native, output, dx, window, file, z, sigma):
    from diagnostics import native_centres

    sys.path.insert(0, str(project / "scripts"))
    import solve

    target = output / f"mesh-{dx}"
    expected = (window[2] - window[0]) // dx
    assert z.shape == (expected + 1, expected + 1) and np.isfinite(z).all()
    if dx == 1000:
        np.testing.assert_array_equal(
            (z[1:, 1:] + z[1:, :-1] + z[:-1, 1:] + z[:-1, :-1]) / 4,
            base.ground[footprint(base, window)],
        )
    with grid(rr, dx, window):
        if not target.exists():
            with tempfile.TemporaryDirectory(dir=output) as temp:
                path = Path(temp) / "build"
                case = path / "wind-5"
                case.mkdir(parents=True)
                # The inlet setup is only used to construct the mesh. Its fields
                # are never supplied to terrainProject or the advection solver.
                src = {
                    "terrain_sha256": w.digest(file),
                    "step_m": dx,
                    "crop_m": window,
                    "smoothing_m": sigma,
                }
                cfg = dict(ground=z, receipt=src, bounds=window, lid_m=4000.0)
                solve.setup(
                    case,
                    expected,
                    case.name,
                    0.3,
                    False,
                    1100,
                    forcing=rr.read(native / "wind-5/input.json")["forcing"],
                    domain=cfg,
                    prepare_only=True,
                )
                for f in ("writeCellCentres", "writeCellVolumes"):
                    solve.native(case, ["postProcess", "-func", f, "-time", "0"])
                rr.write_mesh(case, path / "data")
                path.rename(target)

        class Cut(c.Geometry):
            def read(self, path):
                result = native_centres(path, rr.N)[self.ids]
                if (
                    result.shape != (expected, expected, 13, 3)
                    or not np.isfinite(result).all()
                ):
                    raise ValueError(f"Bad projected wind {path.name}")
                return result

        geo = Cut(target, target)
        check = rr.read(target / "data/mesh-check.json")
        assert check["ground"]["terrain_sha256"] == w.digest(file)
        with np.load(target / "data/mesh.npz") as mesh:
            np.testing.assert_array_equal(z.astype("f4"), mesh["ground_m"])
            np.testing.assert_allclose(mesh["thickness_m"][..., 0], 20, atol=0.001)
        # A terrain-following hexahedron's volume centroid differs from the
        # mean of the four corner heights plus half its thickness on warped
        # faces. Report that displacement rather than snapping it to 10 m.
        check["bottom_centroid_agl_range_m"] = [
            float(geo.agl[..., 0].min()),
            float(geo.agl[..., 0].max()),
        ]
        assert np.all((geo.agl[..., 0] > 9) & (geo.agl[..., 0] < 11))
        return geo, check


def resample(base, values, geo):
    """Interpolate laterally, then vertically in each column at fixed height above local ground."""
    # Lower heights coincide up to numerical roundoff. Above these, layer
    # centres depend on terrain. Clamp the small top offset to the last level.
    levels = np.concatenate((base.agl[..., None], values), axis=3)
    at = RegularGridInterpolator((base.y, base.x), levels)(
        np.stack([geo.xy.imag, geo.xy.real], axis=-1)
    )
    heights = at[..., 0]
    assert np.all(np.diff(heights, axis=-1) > 0)
    hi = np.clip(
        np.sum(geo.agl[..., None] > heights[..., None, :], axis=-1),
        1,
        heights.shape[-1] - 1,
    )
    lo = hi - 1
    lower = np.take_along_axis(at, lo[..., None], axis=2)
    upper = np.take_along_axis(at, hi[..., None], axis=2)
    w = np.clip((geo.agl - lower[..., 0]) / (upper[..., 0] - lower[..., 0]), 0, 1)
    return lower[..., 1:] + w[..., None] * (upper[..., 1:] - lower[..., 1:])


def common(a, rr, c, base, stations, work, records, day, h):
    import project_wrf

    utc = w.stamp(day, h)
    pair = [w.read_forcing(day, t, a.profiles, work, records) for t in (h, h + 1)]
    ref = pair[0][0]
    for k in ("x_m", "y_m", "z_agl_m", "ground_wrf_m"):
        np.testing.assert_array_equal(ref[k], pair[1][0][k])
    for key in w.FIELDS:
        ref[key] = 0.5 * (ref[key].astype(float) + pair[1][0][key].astype(float))
    np.savez(work / "mean.npz", **ref)
    w.reference(a.native, work, utc)
    project_wrf.imported_wind(a.project, work, work / "mean.npz", "5")
    raw = base.read(work / "wrf-5/0/Uwrf")
    rows, _ = c.stations_for_day(stations, utc, base)
    mod, donors = c.innovate(base, raw, rows, c.HOLDOUT)
    expected = next(
        r for r in rr.read(a.data / f"wind-{day}-regional.json") if r["utc"] == utc
    )
    base.write(work / "wrf-5/0/Uwrf", work / "original", mod)
    assert w.digest(work / "original") == expected["projection"]["sha256"]["Uwrf"]
    assert donors == expected["projection"]["donors"] and not set(donors) & set(
        c.HOLDOUT
    )
    return mod, rows, donors, expected


def one(
    a,
    rr,
    c,
    base,
    work,
    dx,
    geo,
    mod,
    rows,
    donors,
    expected,
    stem,
    *,
    window=WINDOW,
    samples_at=None,
):
    target = a.output / f"series-{dx}"
    target.mkdir(exist_ok=True)
    file = target / (stem + ".json")
    phi = target / (stem + ".phi.gz")
    if file.exists():
        r = rr.read(file)
        assert (
            r["utc"] == expected["utc"]
            and r["archive_sha256"] == w.digest(phi)
            and r["common_forcing_sha256"] == expected["projection"]["sha256"]["Uwrf"]
        )
        return r
    with grid(rr, dx, window):
        field = resample(base, mod, geo)
        if dx == 1000:
            np.testing.assert_allclose(field, mod[footprint(base, window)], atol=1e-5)
        # Reuse the unaltered slip and open BC templates on the new geometry.
        dest = work / str(dx)
        dest.mkdir()
        (dest / "wrf-5").symlink_to(work / "wrf-5")
        (dest / "wind-5").symlink_to(a.output / f"mesh-{dx}/wind-5")
        case = dest / "projection"
        checks = c.project(case, dest, "5", geo, field, donors, c.HOLDOUT)
        projected = geo.read(case / "0/U")
        samples = {}
        if samples_at is None:
            samples_at = {
                k: (c.position(rows[k]), rows[k]["observed"]) for k in c.HOLDOUT
            }
        if set(samples_at) & set(donors):
            raise ValueError("A donor appears in the station checks")
        for code, (xy, obs) in samples_at.items():
            samples[code] = dict(
                observed=obs,
                pre_projection=c.diagnostics(geo.wind(field, xy), obs),
                projected=c.diagnostics(geo.wind(projected, xy), obs),
                ground_m=float(geo.sample(geo.ground, xy)),
                xy_m=[xy.real, xy.imag],
                edge_m=min(
                    xy.real - window[0],
                    xy.imag - window[1],
                    window[2] - xy.real,
                    window[3] - xy.imag,
                ),
            )
        with (
            (case / "0/phi").open("rb") as f,
            gzip.GzipFile(
                filename="",
                fileobj=(dest / "tmp.gz").open("wb"),
                mode="wb",
                mtime=0,
                compresslevel=2,
            ) as g,
        ):
            shutil.copyfileobj(f, g)
        (dest / "tmp.gz").replace(phi)
        setting = dict(
            **checks,
            utc=expected["utc"],
            spacing_m=dx,
            withheld=samples,
            common_forcing_sha256=expected["projection"]["sha256"]["Uwrf"],
            archive_sha256=w.digest(phi),
        )
        rr.save(file, setting)
        return setting


def main(a):
    cc, rr, c, base = w.setup(a.project, a.native)
    stations = rr.read(a.stations)
    records = {r["utc"]: r for r in rr.read(a.data / "profiles.json")["hours"]}
    a.output.mkdir(exist_ok=True, parents=True)
    meshes = {
        d: setup(rr, c, a.project, base, a.native, a.output, d) for d in RESOLUTIONS
    }
    print(
        "Meshes verified",
        [(d, m["counts"]["cells"]) for d, (_, m) in meshes.items()],
        flush=True,
    )
    if a.mesh_only:
        return
    output = {d: dict(mesh=m, fields=[]) for d, (_, m) in meshes.items()}
    for day, centre in w.CENTRES.items():
        for h in range(centre - 6, centre + 6):
            if shutil.disk_usage(a.output).free < 2140000000:
                raise OSError("Check free space before continuing")
            with tempfile.TemporaryDirectory(dir=a.output) as tmp:
                work = Path(tmp)
                fields = common(a, rr, c, base, stations, work, records, day, h)
                for d, (geo, _) in meshes.items():
                    r = one(a, rr, c, base, work, d, geo, *fields, f"{day:02d}-{h:02d}")
                    output[d]["fields"].append(r)
                    print(r["utc"], d, r["boundary_relative_closure"], flush=True)
            if a.first_only:
                return
    rr.save(a.data / "terrain-wind.json", output)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("project", "native", "profiles", "stations", "data", "output"):
        p.add_argument(key, type=lambda s: Path(s).resolve())
    p.add_argument("--mesh-only", action="store_true")
    p.add_argument("--first-only", action="store_true")
    main(p.parse_args())
