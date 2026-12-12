"""Generate display fields and partition the regional tracer inventory by distance to sea."""

import argparse
import base64
import hashlib
import json
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.ndimage import distance_transform_edt, map_coordinates
from skimage.measure import marching_cubes

BOUNDS = [380000, 4855000, 501000, 4985000]
SHAPE = (130, 121, 13)
SURFACES = (1e-7, 1e-6)


def packed(a, dtype):
    return base64.b64encode(np.asarray(a, dtype=dtype).tobytes()).decode("ascii")


def coastal_fractions(mask_file):
    # The georeferenced raster is north-up; the case columns increase south-to-north.
    meta = json.loads(mask_file.with_suffix(".json").read_text())
    if (
        meta["bounds_utm_m"] != BOUNDS
        or meta["step_m"] != 40
        or hashlib.sha256(mask_file.read_bytes()).hexdigest() != meta["sha256"]
    ):
        raise ValueError("Marine-mask extent or digest differs from its manifest")
    im = np.asarray(Image.open(mask_file).convert("L"))
    sea = im > 0
    assert im.shape == (3250, 3025) and int(sea.sum()) == meta["water_pixels"]
    # One sample per 40 m pixel. Clip study to land within the computational domain.
    land_distance = distance_transform_edt(~sea, sampling=40.0)
    coast = (~sea) & (land_distance <= 5000)

    def coverage(inner):
        return inner.reshape(130, 25, 121, 25).mean(axis=(1, 3))[::-1]

    return coverage(sea), coverage(coast)


def surfaces(field, heights):
    output = []
    for level in SURFACES:
        if not (field.min() < level < field.max()):
            output.append(dict(level=level, xyz="", tri=""))
            continue
        vs, tri, _, _ = marching_cubes(field, level, allow_degenerate=False)
        z = map_coordinates(heights, vs.T, order=1, mode="nearest")
        xyz = np.column_stack(((vs[:, 1] + 0.5) * 1000, (vs[:, 0] + 0.5) * 1000, z))
        assert np.isfinite(xyz).all() and len(vs) < 65536
        # Horizontal coordinates use two-metre steps to fit 130 km in uint16.
        xyz = np.rint(xyz / np.array([2, 2, 1]))
        assert xyz.min() >= 0 and xyz.max() <= 65535
        output.append(dict(level=level, xyz=packed(xyz, "<u2"), tri=packed(tri, "<u2")))
    return output


def overlap(columns, old_case, xy):
    """Compare equal 1 km cells on exactly the original horizontal support."""
    bounds = old_case["bounds_m"]
    if (
        bounds != [425000, 4906000, 455000, 4936000]
        or old_case["columns_info"]["cell_m"] != 500
    ):
        raise ValueError("Unexpected local case geometry")
    if not np.allclose(old_case["source_xy_m"], xy, atol=0.01, rtol=0):
        raise ValueError("Different reference stacks")
    x = (bounds[0] - BOUNDS[0]) // 1000
    y = (bounds[1] - BOUNDS[1]) // 1000
    regional = columns[y : y + 30, x : x + 30]
    local = np.asarray(old_case["columns"]).reshape(30, 2, 30, 2).mean(axis=(1, 3))
    yy, xx = np.indices(local.shape)
    far = (
        np.hypot(
            bounds[0] / 1000 + xx + 0.5 - xy[0] / 1000,
            bounds[1] / 1000 + yy + 0.5 - xy[1] / 1000,
        )
        >= 10
    )
    return dict(
        local_share_beyond10=float(local[far].sum() / local.sum()),
        regional_share_beyond10_in_window=float(regional[far].sum() / regional.sum()),
        regional_share_in_window=float(regional.sum() / columns.sum()),
        relative_column_l1=float(abs(regional - local).sum() / local.sum()),
    )


def receptor_cells(local_results, day, site, field):
    from pyproj import Transformer

    transform = Transformer.from_crs(4326, 32632, always_xy=True)
    records = json.loads((local_results / "receptors.json").read_text())
    stations = records["cases"][f"{day}-{site}-thermal"]["stations"]
    sites = [(s["name"], s["longitude"], s["latitude"]) for s in stations]
    sites.append(("Savona · Istituto Nautico", 8.48305, 44.30620))
    rows = []
    for name, lon, lat in sites:
        e, n = transform.transform(lon, lat)
        i = int((e - BOUNDS[0]) // 1000)
        j = int((n - BOUNDS[1]) // 1000)
        if not (1 <= i < SHAPE[1] - 1 and 1 <= j < SHAPE[0] - 1):
            raise ValueError(f"{name} outside cell neighbourhood")
        nine = field[j - 1 : j + 2, i - 1 : i + 2, 0]
        rows.append(
            dict(
                name=name,
                cell=[i, j],
                value=float(field[j, i, 0]),
                low=float(nine.min()),
                high=float(nine.max()),
            )
        )
    return rows


def assemble(result_dir, mask_file, local_results, drivers=("rans", "wrf")):
    sea, coast = coastal_fractions(mask_file)
    with np.load(result_dir / "mesh.npz") as mesh:
        heights = mesh["z_msl_m"]
        ground = mesh["ground_m"]
    assert heights.shape == SHAPE and ground.shape == (131, 122)
    yy, xx = np.indices(SHAPE[:2])
    cases = {}
    audit = {}
    for day in [5, 8]:
        for site in ["ferrania", "cengio"]:
            for driver in drivers:
                key = f"{day}-{site}-{driver}"
                qa = json.loads((result_dir / (key + ".json")).read_text())
                assert qa["bounds_m"] == BOUNDS
                c = np.asarray(qa["columns"], dtype=float).reshape(SHAPE[:2])
                with np.load(result_dir / (key + ".npz")) as f:
                    field = f["scalar"]
                assert field.shape == SHAPE and np.isfinite(c).all() and c.sum() > 0
                x, y = qa["source_xy_m"]
                rx = x - BOUNDS[0]
                ry = y - BOUNDS[1]
                km = np.hypot((xx + 0.5) - rx / 1000, (yy + 0.5) - ry / 1000)
                snap = qa["snapshots"][-1]
                shares = {
                    name: float((c * fraction).sum() / c.sum())
                    for name, fraction in [
                        ("sea", sea),
                        ("coast", coast),
                        ("inland", 1 - sea - coast),
                        ("far50", km >= 50),
                    ]
                }
                np.testing.assert_allclose(
                    sum(shares[n] for n in ("sea", "coast", "inland")), 1, atol=1e-9
                )
                receptors = receptor_cells(local_results, day, site, field)
                native_flux = snap["net_tracer_flux_per_patch"]
                old_case = json.loads(
                    (local_results / f"{day}-{site}-thermal.json").read_text()
                )
                common = overlap(c, old_case, (x, y))
                # Preserve the signed native inventory for metrics; clip only the display scale.
                encoded = np.zeros(c.shape, dtype="u1")
                selected = c >= 1e-8
                encoded[selected] = 1 + np.rint(
                    np.clip((np.log10(c[selected]) + 8) / 5, 0, 1) * 250
                ).astype("u1")
                h = ground[round(ry / 1000), round(rx / 1000)]
                cases[key] = dict(
                    x=x,
                    y=y,
                    z=float(h),
                    shares=shares,
                    common=common,
                    receptors=receptors,
                    patch=native_flux,
                    hash=snap["field_sha256"],
                    column=packed(encoded, "u1"),
                    shells=surfaces(field, heights),
                )
                audit[key] = dict(
                    shares=shares,
                    common=common,
                    receptors=receptors,
                    net_flux=native_flux,
                    field_sha256=snap["field_sha256"],
                )
    return dict(bounds=BOUNDS, cases=cases), audit


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("results", type=Path)
    p.add_argument("marine_mask", type=Path)
    p.add_argument(
        "local_results",
        type=Path,
        help="Directory of December_Valley thermal JSON records",
    )
    a = p.parse_args()
    payload, audit = assemble(a.results, a.marine_mask, a.local_results)
    (a.results / "reader.json").write_text(
        json.dumps(payload, separators=(",", ":")) + "\n"
    )
    (a.results / "shoreline-check.json").write_text(json.dumps(audit, indent=2) + "\n")
