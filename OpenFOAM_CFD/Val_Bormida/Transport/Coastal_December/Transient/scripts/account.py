"""Audit plume histories independently of the HTML. Sort discharged mass by its destination."""

import argparse
import hashlib
import json
from pathlib import Path
import numpy as np

from wind_sequence import CENTRES, stamp, digest
from moving_source import MOVING

P = ("west", "east", "south", "north", "top", "ground")
REF = (
    "regional",
    "tag",
    "stationary_tag",
    "anchor_tag",
    "icon_surface_tag",
    "icon_levels_tag",
    "insulated_tag",
    "sc1_tag",
    "pbl_tag",
    "pbl_sc1_tag",
    "pbl_levels_tag",
    "elevated_tag",
    "pbl_elevated_tag",
    "blend_tag",
    *MOVING,
)
SITES = ("ferrania", "cengio")


def assert_equal(value, expected):
    if value != expected:
        raise ValueError(f"{value} != {expected}")


def summarise(result):
    h = result["hours"]
    assert_equal(len(h), 12)
    start = CENTRES[result["day"]] - 6
    init = h[0]["budget"]["initial_s"]
    tagged = result["initial"] == "zero tag"
    assert_equal(tagged, init == 0)
    assert_equal(
        tagged, result["variant"] == "tag" or result["variant"].endswith("_tag")
    )
    n = result["step_s"]
    cumulative = dict.fromkeys(P, 0.0)
    timing = []
    end = init
    stations = h[0]["mean"]["cells_s_m3"]
    cells = {s["name"]: [s["cell"]] for s in stations}
    assert_equal(len(cells), 4)
    for i, t in enumerate(h):
        assert_equal(t["utc"], stamp(result["day"], start + i))
        b = t["budget"]
        assert_equal(b["dt_s"], n)
        assert_equal(b["steps"] * n, 3600)
        np.testing.assert_allclose(
            [b["source_per_s"], b["initial_s"], b["mean_s"], b["final_s"]],
            [1.0, end, t["mean"]["inventory_s"], t["end"]["inventory_s"]],
            rtol=1.0e-9,
            atol=1.0e-8,
        )
        end = b["final_s"]
        for key in P:
            cumulative[key] += b["net_out_s"][key]
        seconds = 3600 * (i + 1)
        total = seconds + init
        closure = (end + sum(cumulative.values()) - total) / seconds
        if (
            abs(closure) > 1.0e-6
            or abs(cumulative["ground"]) > 1.0e-7
            or b["max_step_abs_residual"] > 1e-5
        ):
            raise ValueError("Mass budget failed")
        sea = t["end"]["sea_fraction"] * end
        coast = t["end"]["coastal_land_fraction"] * end
        inside = end - sea - coast
        lateral = sum(cumulative[k] for k in P[:4])
        top = cumulative["top"]
        # Exact denominator for an initially empty tag, and a distinct accounting
        # of the total mass for a control with a non-zero pre-existing inventory.
        mass_split = np.array([inside, coast, sea, lateral, top]) / total * 100
        np.testing.assert_allclose(mass_split.sum(), 100.0, atol=1e-4, rtol=0.0)
        if min(mass_split) < -1e-5:
            raise ValueError("Re-entry requires a signed budget")
        row = dict(
            hours=i + 1,
            in_domain_s=end,
            closure=closure,
            per100=mass_split.tolist(),
            beyond10_pct=100 * t["end"]["beyond_10km_fraction"],
            beyond50_pct=100 * t["end"]["beyond_50km_fraction"],
            centre_km=t["end"]["centre_from_source_km"],
        )
        if not (0 <= row["beyond50_pct"] <= row["beyond10_pct"] <= 100 + 1.0e-7):
            raise ValueError("Non-nested radial inventory")
        timing.append(row)
        for m in t["mean"]["cells_s_m3"]:
            series = cells[m["name"]]
            assert_equal(series[0], m["cell"])
            if not m["low"] <= m["value"] <= m["high"]:
                raise ValueError("Outside neighbourhood")
            series.append([m["low"], m["value"], m["high"]])
    for key, series in list(cells.items()):
        assert_equal(len(series), 13)
        values = np.array(series[1:]) * 1e6
        cells[key] = dict(
            cell=series[0],
            hourly=values[:, 1].tolist(),
            mean=float(values[:, 1].mean()),
            peak=float(values[:, 1].max()),
            envelope_of_mean=values.mean(axis=0)[[0, 2]].tolist(),
        )
    return dict(
        case=result["id"],
        initial_s=init,
        deltaT_s=n,
        carrier=result["carrier"],
        tag=tagged,
        max_step_residual=max(t["budget"]["max_step_abs_residual"] for t in h),
        max_hour_residual=max(abs(t["budget"]["relative_hour_closure"]) for t in h),
        max_Co=max(t["budget"]["dt_max_Co"] for t in h),
        max_negative_inventory=max(
            t[k]["negative_inventory_fraction"] for t in h for k in ("mean", "end")
        ),
        timeline=timing,
        net_out_s=cumulative,
        samples=cells,
    )


def compact(v):
    if isinstance(v, float):
        return float(f"{v:.10g}")
    if isinstance(v, dict):
        return {k: compact(e) for k, e in v.items()}
    if isinstance(v, list):
        return [compact(e) for e in v]
    return v


def compare(case, base, cache):
    # Numerical sensitivity on matched time windows, not a meteorological score.
    if case["day"] != base["day"] or case["site"] != base["site"]:
        raise ValueError("Different source or period")
    comparisons = []
    for a, b in zip(case["hours"], base["hours"], strict=True):
        assert_equal(a["utc"], b["utc"])
        _, d = a["utc"].split("12-")
        key = d[:5].replace("T", "-")

        def read(ref, record):
            f = cache / ref["id"] / (key + ".npz")
            assert_equal(
                hashlib.sha256(f.read_bytes()).hexdigest(), record["output_sha256"]
            )
            with np.load(f) as z:
                m = z["end"].astype(float)
                np.testing.assert_allclose(
                    m.sum(), record["budget"]["final_s"], rtol=1e-6
                )
                return m

        x, y = read(case, a), read(base, b)
        l1 = abs(x - y).sum() / y.sum()
        overlap = np.minimum(x / x.sum(), y / y.sum()).sum()
        # Total variation of the two normalised distributions equals 1 - overlap.
        np.testing.assert_allclose(
            1 - overlap, 0.5 * abs(x / x.sum() - y / y.sum()).sum(), atol=1e-8
        )
        comparisons.append([float(l1), float(overlap)])
    vals = np.array(comparisons)
    return dict(
        reference=base["id"],
        final_L1=float(vals[-1, 0]),
        max_L1=float(vals[:, 0].max()),
        final_overlap=float(vals[-1, 1]),
        min_overlap=float(vals[:, 1].min()),
    )


def assemble(data, work, complete=True, require=False, *, select=None):
    runs = {
        r["id"]: r
        for r in [
            json.loads(p.read_bytes()) for p in sorted((data / "runs").glob("*.json"))
        ]
    }
    if select is not None:
        runs = {k: runs[k] for k in sorted(select)}
    if complete:
        expected = {
            f"{day}-{s}-{variant}-{n}"
            for day in CENTRES
            for s in SITES
            for variant, n in [
                *((key, 60) for key in REF),
                ("tag", 30),
                ("stationary_tag", 30),
            ]
        }
        if missing := expected - runs.keys():
            raise ValueError(f"Missing runs: {sorted(missing)}")
    output = {}
    for key, r in runs.items():
        row = summarise(r)
        output[key] = row
        prefix = f"{r['day']}-{r['site']}"
        assert_equal(key, f"{prefix}-{r['variant']}-{r['step_s']}")
        reference = runs.get(prefix + "-tag-60")
        if reference is not None and key != reference["id"]:
            if require:
                # The tall mesh pads the 13 original source layers with four zero
                # layers. The serialised field cannot have the 13-layer hash.
                # Check the imported parent and the invariant padded field.
                if r["variant"] in ("elevated_tag", "pbl_elevated_tag"):
                    assert_equal(r["grid"], [130, 121, 17])
                    assert_equal(
                        r["reference_source_sha256"], reference["source_sha256"]
                    )
                    assert_equal(r["injection_xy_m"], reference["injection_xy_m"])
                    for hour in r["hours"]:
                        assert_equal(hour["source_sha256"], r["source_sha256"])
                elif r["variant"] in MOVING:
                    check_handoff(data, r, reference)
                else:
                    assert_equal(r["source_sha256"], reference["source_sha256"])
            row["vs_reference"] = compare(r, reference, work)
        if r["step_s"] == 30 and r["variant"] != "tag":
            row["step_change"] = compare(r, runs[key[:-2] + "60"], work)
        print(
            key,
            "of 100:",
            *[round(n, 2) for n in row["timeline"][-1]["per100"]],
            "overlap",
            round(row.get("vs_reference", {}).get("final_overlap", 1), 3),
        )
    return compact(
        dict(
            accounting="of 100 units emitted within the window if tagged, otherwise of 100 units of starting stock plus 12 h emissions",
            per100=[
                "inland",
                "land_within_5km_of_sea",
                "over_sea",
                "exited_sides",
                "exited_top",
            ],
            beyond10_pct="share of remaining airborne stock, by planimetric radius from source",
            sample_units="microgram per cubic metre per gram per second of passive tracer",
            sample_support="ground layer of 1 km cell, envelope is the mean of hourly neighbourhood extrema",
            cases=output,
        )
    )


def check_handoff(data, result, reference):
    """Test that only the stated dimensions of this experiment changed."""
    manifest = data / "release.json"
    identity = digest(manifest)
    records = json.loads(manifest.read_bytes())["releases"]
    assert_equal(result["reference_source_sha256"], reference["source_sha256"])
    assert_equal(result["injection_xy_m"], None)
    assert_equal(result["source_sha256"], None)
    assert_equal(result["source_xy_m"], reference["source_xy_m"])
    for row, orig in zip(result["hours"], reference["hours"], strict=True):
        assert_equal(row["utc"], orig["utc"])
        assert_equal(row["phi_sha256"], orig["phi_sha256"])
        key = row["utc"][8:13].replace("T", "-") + "-" + result["site"]
        rc = records[key]
        assert_equal(rc["phi_sha256"], row["phi_sha256"])
        note = row["handoff"]
        assert_equal(note["release_sha256"], identity)
        assert_equal(note["injection_xy_m"], rc["injection_xy_m"])
        delta = np.array(note["injection_xy_m"]) - rc["source_xy_m"]
        np.testing.assert_allclose(
            delta,
            np.array(rc["wind"]["utm_m_s"]) * 150 / rc["wind"]["speed_m_s"],
            rtol=0.0,
            atol=1.0e-7,
        )
        if result["variant"] == "analytic_tag":
            assert_equal(note["mode"], "rise_only")
            assert_equal(note["raw_mean_agl_m"], rc["diagnostic"]["mean_agl_m"])
        elif result["variant"] == "rotate_tag":
            assert_equal(note["mode"], "original_vertical")
        else:
            assert_equal(note["mode"], rc["hybrid"]["kind"])
            np.testing.assert_allclose(
                note["raw_mean_agl_m"], rc["hybrid"]["mean_agl_m"], rtol=1.0e-11
            )
        if (
            result["variant"] != "host_tag"
            and note["plan_centroid_displacement_m"] > 1.0e-5
        ):
            raise ValueError("Horizontal transfer lost its centre")
        if (
            len(row["source_sha256"]) != 64
            or row["source_sha256"] == reference["source_sha256"]
        ):
            raise ValueError("Missing or unchanged hourly source")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("work", type=Path)
    p.add_argument("--partial", action="store_true")
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    digest = assemble(a.data, a.work, not a.partial, True)
    if a.out:
        a.out.write_text(
            json.dumps(
                digest, ensure_ascii=False, allow_nan=False, separators=(",", ":")
            )
            + "\n"
        )
