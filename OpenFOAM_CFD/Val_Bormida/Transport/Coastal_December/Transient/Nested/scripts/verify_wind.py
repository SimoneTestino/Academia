"""Wind at the same three addresses in the parent and four nested calculations."""

import argparse
from pathlib import Path

import numpy as np
from local_flow import CONFIG, DATA, SITES, require, w
from surface import TRANSIENT, content, digest, read


def references(a):
    parent = TRANSIENT / "data"
    cc, rr, c, base = w.setup(a.project, a.native)
    check = {z["utc"]: z for z in read(a.wind_traces / "traces.json")["records"]}
    assert len(check) == 24
    meta = read(DATA / "wind-A.json")["fields"]
    output = []
    stamps = read(parent / "wind-5-regional.json") + read(
        parent / "wind-8-regional.json"
    )
    for full, local in zip(stamps, meta, strict=True):
        time = local["utc"]
        assert (
            full["utc"] == time
            and local["common_forcing_sha256"] == full["projection"]["sha256"]["Uwrf"]
        )
        assert full["projection"]["sha256"]["phi"] == check[time]["phi"]
        key = time[8:10] + "-" + time[11:13]
        f = a.regional / (key + ".wind.npz")
        assert digest(f) == check[time]["velocity_sha256"]
        with np.load(f) as z:
            vel = z["uvw"].astype(float)
        withheld = {}
        for code in SITES:
            v = local["withheld"][code]
            point = complex(*v["xy_m"])
            at_site = base.wind(vel, point)
            report = c.diagnostics(at_site, v["observed"])
            if code in full["withheld"]:
                ref = full["withheld"][code]
                assert ref["observed"] == v["observed"]
                assert abs(ref["projected"]["speed_m_s"] - report["speed_m_s"]) < 2e-6
            withheld[code] = dict(
                observed=v["observed"],
                ground_m=float(base.sample(base.ground, point)),
                projected=report,
                xy_m=v["xy_m"],
            )
        output.append(
            dict(
                utc=time,
                common_forcing_sha256=local["common_forcing_sha256"],
                sha256=full["projection"]["sha256"],
                velocity_sha256=digest(f),
                withheld=withheld,
            )
        )
    content(DATA / "regional.json", output, a.write)


def summarize(rows, orientation):
    s = np.array([v["observed"]["speed_m_s"] for v in rows])
    stats = [v["projected"] for v in rows]
    p = np.array([q["speed_m_s"] for q in stats])
    d = np.array([q["dir_error_deg"] for q in stats], float)
    v = np.array([q["vector_error_m_s"] for q in stats], float)
    diff = p - s
    own = s < 0.5
    flag = p < 0.5
    return dict(
        n=len(s),
        obs=float(s.mean()),
        calc=float(p.mean()),
        bias=float(diff.mean()),
        mae=float(abs(diff).mean()),
        nmae=float(abs(diff).sum() / s.sum()),
        rmse=float(np.sqrt((diff**2).mean())),
        positive=int((s > 0).sum()),
        within20=int(((s > 0) & (abs(diff) <= 0.2 * s + 1e-12)).sum()),
        vector_n=int(np.isfinite(v).sum()),
        vector_mae=float(np.nanmean(v)) if np.isfinite(v).any() else None,
        direction_n=int(sum(orientation)),
        direction_mae=float(d[orientation].mean()) if any(orientation) else None,
        calm=int(own.sum()),
        hits=int((flag & own).sum()),
        false=int((flag & ~own).sum()),
        miss=int((~flag & own).sum()),
    )


def checks(tags):
    full = read(DATA / "regional.json")
    assert len(full) == 24 and len({r["utc"] for r in full}) == 24
    data = {"regional": full}
    survey_path = next(
        d for d in TRANSIENT.iterdir() if d.name.lower() == "assimilation"
    )
    survey = read(
        next(d for d in survey_path.iterdir() if d.name.lower() == "exposure")
        / "data/terrain.json"
    )["sites"]
    proof = {}
    for tag in tags:
        run = read(DATA / f"wind-{tag}.json")
        mesh = run["mesh"]
        dx, sigma = CONFIG[tag]
        require(
            mesh["counts"]["cells"] == 13 * (24000 // dx) ** 2
            and mesh["native_check"] == "Mesh OK."
            and run["smoothing_m"] == sigma,
            "Mesh family",
        )
        current = run["fields"]
        for left, right in zip(full, current, strict=True):
            for k in ("utc", "common_forcing_sha256"):
                require(left[k] == right[k], "Different atmospheric input")
            require(
                not set(SITES) & set(right["donors"]), "Leakage into weather analyses"
            )
            for code in SITES:
                p = left["withheld"][code]
                q = right["withheld"][code]
                require(
                    p["xy_m"] == q["xy_m"]
                    and p["observed"] == q["observed"]
                    and q["edge_m"] > 4000,
                    "Incompatible samples",
                )
                np.testing.assert_allclose(
                    q["xy_m"], survey[code]["utm32_m"], rtol=0, atol=0.002
                )
        proof[tag] = dict(
            cells=mesh["counts"]["cells"],
            step=dx,
            sigma=sigma,
            max_closure=max(q["boundary_relative_closure"] for q in current),
            max_mean_abs_div_s=max(
                q["volume_projection"]["meanAbsDivergenceAfter"] for q in current
            ),
            max_abs_div_s=max(
                q["volume_projection"]["maxAbsDivergenceAfter"] for q in current
            ),
            max_skewness=mesh["maximum_skewness"],
            max_non_orthogonality_deg=mesh["maximum_nonorthogonality_deg"],
        )
        require(
            proof[tag]["max_closure"] < 1e-7
            and proof[tag]["max_mean_abs_div_s"] < 1.0e-7,
            "Pressure balance",
        )
        data[tag] = current
    positions = {}
    for k in SITES:
        elevations = {
            key: rows[0]["withheld"][k]["ground_m"] for key, rows in data.items()
        }
        for name, rows in data.items():
            require(
                all(r["withheld"][k]["ground_m"] == elevations[name] for r in rows),
                "Different surface",
            )
        loc = survey[k]
        positions[k] = dict(
            register_m=loc["registered_m"],
            terrain_m=loc["centre_m"],
            anemometer_height_m=None,
            model_m=elevations,
            interior_distance_m=data["A"][0]["withheld"][k]["edge_m"],
        )
    result = {}
    for span, idx in [("5", range(12)), ("8", range(12, 24)), ("paired", range(24))]:
        scores = {}
        for key in (*SITES, "all"):
            codes = SITES if key == "all" else [key]
            panel = {
                variant: [records[i]["withheld"][code] for i in idx for code in codes]
                for variant, records in data.items()
            }
            same = np.logical_and.reduce(
                [
                    [r["projected"]["dir_error_deg"] is not None for r in vals]
                    for vals in panel.values()
                ]
            )
            scores[key] = {
                variant: summarize(vals, same) for variant, vals in panel.items()
            }
            if span == "paired":
                print(
                    key,
                    " ".join(
                        f"{variant} {v['nmae']:.3f}"
                        for variant, v in scores[key].items()
                    ),
                    flush=True,
                )
        result[span] = scores
    return dict(proof=proof, positions=positions, scores=result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reference", action="store_true")
    for name in ("project", "native", "wind-traces", "regional"):
        p.add_argument("--" + name, type=Path)
    p.add_argument("--partial", action="store_true")
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    require(
        __debug__ and not (a.partial and a.write),
        "Use assertions, publish full panels only",
    )
    if a.reference:
        references(a)
    else:
        tags = (
            [k for k in CONFIG if (DATA / f"wind-{k}.json").is_file()]
            if a.partial
            else CONFIG
        )
        result = checks(tags)
        if not a.partial:
            content(DATA / "wind-scores.json", result, a.write)
