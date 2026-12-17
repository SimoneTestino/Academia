"""Compact fields for the 3-D reader. Physical values always come from native fields."""

from pathlib import Path
import numpy as np
from datetime import datetime, timedelta, timezone
import argparse
import base64
import json
import hashlib
import zlib
import account


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path):
    return json.loads(path.read_bytes())


def pack(x):
    data = np.ascontiguousarray(x).tobytes()
    code = base64.b64encode(zlib.compress(data, 9)).decode("ascii")
    if zlib.decompress(base64.b64decode(code)) != data:
        raise ValueError("Binary transport failed")
    return code


def volume(a, dz, stock, decades=8):
    if decades not in (8,10):
        raise ValueError("Unsupported logarithmic coding")
    if not np.isfinite(a).all() or a.max() > 10.0**(decades-13) or a.min() < -1e-12:
        raise ValueError(f"Display support exceeded {a.min()} {a.max()}")
    norm = (np.log10(np.maximum(a, 1.0e-13)) + 13.0) * 254.0 / decades
    code = np.where(a < 1.0e-13, 0, 1 + np.rint(norm)).astype("u1")
    # Transfer is log-quantised, never used for receptor or mass arithmetic.
    equivalent = np.where(
        code, 10.0 ** ((code.astype(float) - 1.0) * decades / 254.0 - 13.0), 0.0
    )
    native = float(np.sum(a * dz) * 1.0e6)
    np.testing.assert_allclose(native, stock, rtol=3e-7)
    loss = np.sum(np.where(code == 0, np.abs(a), 0) * dz) * 1e6 / stock
    drift = np.sum(np.abs(a - equivalent) * dz) * 1e6 / stock
    if drift > 0.04 or loss > 0.002:
        raise ValueError("Display representation too coarse")
    return pack(code.transpose(2, 0, 1)), dict(
        rel_L1=float(drift), not_drawn=float(loss)
    )


def case(a, dz, coord, record, routes):
    name = record["id"]
    ledger = account.summarise(record)
    assert record["carrier"] == "regional" and record["variant"] == "tag"
    x, y = record["source_xy_m"]
    out = dict(position=[(x - 380000) / 1000, (y - 4855000) / 1000], steps=[])
    unpack = []
    for h, t in zip(record["hours"], ledger["timeline"], strict=True):
        utc = datetime.fromisoformat(h["utc"]).astimezone(timezone.utc)
        k = utc.strftime("%d-%H")
        path = a.work / name / (k + ".npz")
        if sha(path) != h["output_sha256"]:
            raise ValueError("Native field changed")
        if routes[k]["phi"] != h["phi_sha256"]:
            raise ValueError("Wrong wind overlay")
        with np.load(path) as arrays:
            z = arrays["volume"].astype("f8")
            packet, stats = volume(z, dz, t["in_domain_s"])
            np.testing.assert_allclose(
                arrays["end"], np.sum(z * dz * 1e6, axis=-1), rtol=1.0e-6, atol=1.0e-10
            )
        # 150–250 m changes in address can put a station in a different 1 km cell.
        with np.load(a.work / name / (k + ".surface.npz")) as arrays:
            plane = arrays["mean"].astype(float)
        ground = []
        for i, j in coord:
            ground.append(plane[j, i] * 1.0e6)
        np.testing.assert_allclose(
            np.array(ground[:3]),
            [s["value"] * 1.0e6 for s in h["mean"]["cells_s_m3"][:3]],
            atol=1.0e-20,
            rtol=1.0e-7,
        )
        out["steps"].append(
            dict(
                wind=k,
                end=(utc + timedelta(hours=1)).strftime("%H:%M"),
                mass=t["per100"],
                distance=t["beyond10_pct"],
                centre=t["centre_km"],
                level=ground,
                volume=packet,
            )
        )
        unpack.append(dict(utc=h["utc"], field=h["output_sha256"], **stats))
    return out, unpack


def build(a):
    with np.load(a.mesh) as m:
        dz = m["thickness_m"].astype(float)
        x, y = m["x_m"], m["y_m"]
        np.testing.assert_allclose(x, 380500 + np.arange(121) * 1000)
        np.testing.assert_allclose(y, 4855500 + np.arange(130) * 1000)
        z = m["z_msl_m"].astype(float)
        nodes = m["ground_m"].astype(float)
        ground = 0.25 * (
            nodes[:-1, :-1] + nodes[:-1, 1:] + nodes[1:, :-1] + nodes[1:, 1:]
        )
        np.testing.assert_allclose(ground + dz.sum(axis=2), 4000.0, atol=0.005)
        # A terrain-following hexahedron's volume centroid need not equal
        # the midpoint of the mean upper and lower face elevations.
        roofs = ground[..., None] + np.cumsum(dz, axis=2)
        if not ((z < roofs) & (z > roofs - dz)).all():
            raise ValueError("Cell centroid outside its vertical interval")
        np.testing.assert_allclose(
            dz[..., :9],
            np.broadcast_to([20, 25, 35, 45, 60, 80, 100, 130, 155], dz[..., :9].shape),
        )
        np.testing.assert_allclose(
            dz[..., 9:] / (3350.0 - ground[..., None]),
            np.broadcast_to([0.18, 0.22, 0.28, 0.32], dz[..., 9:].shape),
            atol=0.00001,
        )
    nodes = load(a.data / "stations.json")["sites"]
    coord = [s["main"]["cell"] for s in nodes]
    sites = []
    for s in nodes:
        x, y = s["main"]["utm_m"]
        sites.append(
            dict(
                id=s["id"],
                name=s["name"],
                kind=s["kind"],
                xy=[(x - 380000) / 1000, (y - 4855000) / 1000],
                changed=s.get("cell_changed", False),
            )
        )
    strata = pack(np.rint(ground * 10.0).astype("<i2"))
    winds = {}
    routes = {}
    for t in load(a.traces / "traces.json")["records"]:
        key = Path(t["name"]).stem
        assert sha(a.traces / t["name"]) == t["sha256"]
        with np.load(a.traces / t["name"]) as m:
            winds[key] = dict(
                n=pack(m["counts"]), p=pack(m["points"]), segments=len(m["counts"])
            )
        routes[key] = t
    assert len(winds) == 24
    payload = dict(
        version=1,
        crs="EPSG:32632",
        width=121,
        height=130,
        z=13,
        ground=strata,
        sites=sites,
        winds=winds,
        cases={},
    )
    meta = dict(
        mesh_hash=sha(a.mesh),
        traces_hash=sha(a.traces / "traces.json"),
        source="C/Q (s/m³) at hour end. Serialised in z,y,x order, y increasing northwards. Zero below 1e-13, otherwise 1+round((log10(C/Q)+13)×254/8). Ground in decimetres in south-to-north rows. Numeric values come from the full fields.",
        audit={},
    )
    for d in (5, 8):
        for s in ("ferrania", "cengio"):
            p = a.data / "runs" / f"{d}-{s}-tag-60.json"
            out, stats = case(a, dz, coord, load(p), routes)
            payload["cases"][f"{d}-{s}"] = out
            meta["audit"][p.stem] = stats
    response = load(a.data / "surface-response.json")
    payload["bragno"] = {}
    for day in (5, 8):
        diff = next(r for r in response["paired"][f"{day}-tag"] if r["id"] == "1044")
        derived = dict()
        for s in ("ferrania", "cengio"):
            r = next(
                r for r in response["cases"][f"{day}-{s}-tag-60"] if r["id"] == "1044"
            )
            vals = [row["level"][1] for row in payload["cases"][f"{day}-{s}"]["steps"]]
            np.testing.assert_allclose(vals, r["hourly"], rtol=1.0e-7, atol=1.0e-16)
            derived[s] = dict(mean=r["mean"], distance=r["distance_km"])
        gap = derived["cengio"]["mean"] - derived["ferrania"]["mean"]
        np.testing.assert_allclose(gap, diff["cengio_minus_ferrania"], rtol=1e-10)
        grid = np.array(diff["difference_at_same_neighbour"])
        if int((grid * gap > 0).sum()) != diff["cells_sharing_central_sign"]:
            raise ValueError("Invalid spatial consistency")
        # This specific editorial example depends on a reversal. Fail closed
        # when rebuilding against another ensemble or new coordinates.
        if (
            (gap > 0) != (day == 5)
            or abs(gap) < 0.001
            or (grid * gap > 0).sum() != (8 if day == 5 else 9)
        ):
            raise ValueError("Re-examine the Bragno text and changing rank")
        derived["field"] = grid.tolist()
        payload["bragno"][str(day)] = derived
    payload = account.compact(payload)
    a.output.parent.mkdir(exist_ok=True, parents=True)
    a.output.write_text(
        json.dumps(payload, ensure_ascii=False, allow_nan=False, separators=(",", ":"))
        + "\n"
    )
    errors = [s for series in meta["audit"].values() for s in series]
    meta.update(
        max_rel_L1=max(s["rel_L1"] for s in errors),
        max_omission=max(s["not_drawn"] for s in errors),
        packed_sha256=sha(a.output),
        bytes=a.output.stat().st_size,
    )
    print(meta["bytes"], meta["max_rel_L1"], meta["max_omission"])
    (a.data / "display.json").write_text(
        json.dumps(meta, allow_nan=False, ensure_ascii=False, indent=2) + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("mesh", "work", "data", "traces", "output"):
        p.add_argument(k, type=Path)
    build(p.parse_args())
