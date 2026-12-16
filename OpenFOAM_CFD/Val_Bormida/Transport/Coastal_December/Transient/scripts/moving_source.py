"""Conservative, moment-audited mapping of heated jet sections to valley cells."""

import argparse
from pathlib import Path
import math
import json
import numpy as np
from wind_sequence import setup, digest
from boundary_layer import write_field

MOVING = ("rotate_tag", "analytic_tag", "adaptive_tag", "host_tag", "pbl_adaptive_tag")


def bracket(axis, x):
    if x < axis[0]:
        return [(0, 1.0)]
    if x >= axis[-1]:
        return [(len(axis) - 1, 1.0)]
    i = int(np.searchsorted(axis, x, side="right"))
    f = (x - axis[i - 1]) / (axis[i] - axis[i - 1])
    return [(i - 1, 1 - f), (i, f)]


def distribute(geo, vol, point, h, f, nearest=False):
    """Use cell centres at actual terrain-following heights. No negative weights."""
    x, y = point
    if not (geo.x[0] < x < geo.x[-1] and geo.y[0] < y < geo.y[-1]):
        raise ValueError("Source outside interpolation support")
    if (
        len(h) != len(f)
        or min(f) < 0
        or min(h) < 0
        or not math.isclose(sum(f), 1, abs_tol=1e-10)
    ):
        raise ValueError("Bad heat profile")
    if nearest:
        nodes = [(int(np.argmin(abs(geo.x - x))), int(np.argmin(abs(geo.y - y))), 1.0)]
    else:
        nodes = [
            (i, j, px * py)
            for i, px in bracket(geo.x, x)
            for j, py in bracket(geo.y, y)
        ]
    raw = np.zeros_like(vol, dtype="f8")
    clamped = 0.0
    for i, j, w in nodes:
        z = geo.agl[j, i]
        if max(h) >= z[-1] or min(np.diff(z)) <= 0:
            raise ValueError("Unsupported vertical column")
        for a, b in zip(h, f, strict=True):
            if a < z[0]:
                clamped += w * b
            for k, v in bracket(z, a):
                raw[j, i, k] += w * b * v
    total = raw.sum()
    dz = np.sum(raw * geo.agl) - np.dot(h, f)
    location = (raw.sum(-1) * geo.xy).sum() / total
    miss = abs(location - complex(x, y))
    np.testing.assert_allclose(total, 1.0, atol=2e-10, rtol=0.0)
    if raw.min() < 0 or miss > (math.sqrt(0.5) * 1000 + 0.01 if nearest else 1.0e-5):
        raise ValueError("Non-conservative or misplaced point release")
    if dz < -1.0e-7 or dz > clamped * geo.agl[..., 0].max() + 1.0e-7:
        raise ValueError("Centroid displacement not explained by first-layer clipping")
    return raw / vol, dict(
        assigned_mean_agl_m=float(np.sum(raw * geo.agl) / total),
        plan_centroid_displacement_m=float(miss),
        subcentre_fraction=float(clamped),
        receiving_cells=int((raw > 0).sum()),
    )


class Transfer:
    def __init__(self, a, geo, vol, reference, meta, site):
        self.site = site
        self.geo, self.vol = geo, vol
        self.records = json.loads((a.data / "release.json").read_bytes())["releases"]
        self.hash = digest(a.data / "release.json")
        stack = a.project / "Transport/December_Valley/data/stack-transfer.json"
        if digest(stack) != meta["heat_transfer"]["reference_sha256"]:
            raise ValueError("Unrecognised stack section")
        self.base = json.loads(stack.read_bytes())["records"][-1]
        self.xy = meta["source_xy_m"]
        self.check_initial(meta, reference)
        self.mode = a.variant

    def check_initial(self, meta, reference):
        from diagnostics import field

        old = field(
            (reference / "0/source").read_text(), "internalField", self.geo.ids.size
        )[self.geo.ids]
        test, _ = distribute(
            self.geo,
            self.vol,
            meta["injection_xy_m"],
            self.base["height_m"],
            self.base["flux_fraction"],
        )
        np.testing.assert_allclose(
            test * self.vol, old * self.vol, rtol=2.0e-8, atol=2.0e-12
        )

    def evaluate(self, key, phi_hash):
        record = self.records[key + "-" + self.site]
        if record["phi_sha256"] != phi_hash or record["source_xy_m"] != self.xy:
            raise ValueError(
                "The hourly handoff is tied to the wrong wind or coordinates"
            )
        point = record["injection_xy_m"]
        if self.mode == "rotate_tag":
            name, h, f = (
                "original_vertical",
                self.base["height_m"],
                self.base["flux_fraction"],
            )
        elif self.mode == "analytic_tag":
            name, h, f = "rise_only", [record["diagnostic"]["mean_agl_m"]], [1.0]
        elif self.mode in ("adaptive_tag", "host_tag", "pbl_adaptive_tag"):
            new = record["hybrid"]
            name, h, f = new["kind"], new["height_m"], new["fraction"]
        else:
            raise ValueError("Unknown thermal case")
        source, checks = distribute(
            self.geo, self.vol, point, h, f, self.mode == "host_tag"
        )
        np.testing.assert_allclose(
            np.sum(source * self.vol), 1.0, atol=1.0e-10, rtol=0.0
        )
        note = dict(
            mode=name,
            raw_mean_agl_m=float(np.dot(h, f)),
            injection_xy_m=point,
            crosswind_m_s=record["wind"]["speed_m_s"],
            release_sha256=self.hash,
            **checks,
        )
        return source, note

    def install(self, case, key, phi_hash):
        v, note = self.evaluate(key, phi_hash)
        target = case / "0/source"
        write_field(target, self.geo, "source", v)
        return {"source_sha256": digest(target), "handoff": note}


def check(a):
    _, rr, c, geo = setup(a.project, a.native)
    from diagnostics import field

    vol = field((a.native / "wind-5/0/V").read_text(), "internalField", geo.ids.size)[
        geo.ids
    ]
    for mode in MOVING:
        a.variant = mode
        measures = []
        for day in (5, 8):
            for site in ("ferrania", "cengio"):
                case = a.conditioned / f"tracer-{day}-{site}-wrf"
                q = Transfer(a, geo, vol, case, rr.read(case / "input.json"), site)
                for key in sorted((a.sequence / "regional").glob(f"{day:02d}-*.json")):
                    v, b = q.evaluate(
                        key.stem, rr.read(key)["projection"]["sha256"]["phi"]
                    )
                    measures.append(b)
        if len(measures) != 48:
            raise ValueError("Incomplete transfer audit")
        print(
            mode,
            len(measures),
            "maximum horizontal shift [m]",
            max(m["plan_centroid_displacement_m"] for m in measures),
            "maximum vertical shift [m]",
            max(abs(m["raw_mean_agl_m"] - m["assigned_mean_agl_m"]) for m in measures),
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("project", "native", "conditioned", "sequence", "data"):
        p.add_argument(key, type=Path)
    check(p.parse_args())
