"""Re-score the registered projection test with only archived evidence, without OpenFOAM."""

from pathlib import Path
import argparse
import json
import math
import statistics as stats

IDS = ("ME00338", "ME00200", "ME00045")
METHODS = ("native", "restricted", "refined")


def read(path):
    return json.loads(path.read_bytes())


def metrics(pairs, name):
    x = [float(r["obs"]["speed_m_s"]) for r in pairs]
    y = [float(r[name]["speed_m_s"]) for r in pairs]
    delta = [b - a for a, b in zip(x, y)]
    da = []
    vector = []
    for r in pairs:
        obs = r["obs"]
        test = r[name]
        if all(r[m]["dir_error_deg"] is not None for m in METHODS):
            error = abs((test["from_deg"] - obs["from_deg"] + 180) % 360 - 180)
            assert abs(error - test["dir_error_deg"]) < 1e-8
            da.append(error)
        if test["vector_error_m_s"] is not None:
            vector.append(test["vector_error_m_s"])
    return dict(
        pairs=len(x),
        mean_observed_m_s=stats.mean(x),
        mean_estimated_m_s=stats.mean(y),
        bias_m_s=stats.mean(delta),
        mae_m_s=stats.mean(map(abs, delta)),
        rmse_m_s=math.sqrt(stats.mean(z * z for z in delta)),
        nmae=sum(map(abs, delta)) / sum(x) if sum(x) else None,
        positive=sum(z > 0 for z in x),
        within20=sum(a > 0 and abs(d) <= 0.2 * a for a, d in zip(x, delta)),
        direction_pairs=len(da),
        direction_mae_deg=stats.mean(da) if da else None,
        vector_pairs=len(vector),
        vector_mae_m_s=stats.mean(vector) if vector else None,
        calm_observed=sum(a < 0.5 for a in x),
        calm_detected=sum(a < 0.5 and b < 0.5 for a, b in zip(x, y)),
        calm_false=sum(a >= 0.5 and b < 0.5 for a, b in zip(x, y)),
    )


def compile_report(data, network):
    stations = read(network)["stations"]
    reference = read(data / "wind-5-regional.json") + read(
        data / "wind-8-regional.json"
    )
    result = read(data / "terrain-wind.json")
    assert len(reference) == len(set(r["utc"] for r in reference)) == 24
    metadata = {}
    pairs = []
    for k in ("1000", "500"):
        rec = result[k]
        assert rec["mesh"]["counts"]["cells"] == (60000 // int(k)) ** 2 * 13
        assert rec["mesh"]["bounds_m"] == [420000, 4885000, 480000, 4945000]
        assert len(rec["fields"]) == len(reference)
    for x, y, z in zip(reference, result["1000"]["fields"], result["500"]["fields"]):
        assert (
            x["projection"]["sha256"]["Uwrf"]
            == y["common_forcing_sha256"]
            == z["common_forcing_sha256"]
        )
        assert x["utc"] == y["utc"] == z["utc"]
        for r in (y, z):
            assert not set(r["donors"]) & set(IDS)
            assert r["donors"] == x["projection"]["donors"]
            assert r["boundary_relative_closure"] < 1e-7
            assert r["volume_projection"]["meanAbsDivergenceAfter"] < 1e-10
        for site in IDS:
            a, b, c = (v["withheld"][site] for v in (x, y, z))
            assert a["observed"] == b["observed"] == c["observed"]
            assert a["observed"]["speed_m_s"] >= 0
            assert (
                abs(a["pre_projection"]["speed_m_s"] - b["pre_projection"]["speed_m_s"])
                < 1e-6
            )
            assert b["xy_m"] == c["xy_m"] and b["edge_m"] == c["edge_m"]
            evidence = dict(
                name=stations[site]["name"],
                elevation_m=stations[site]["elevation_m"],
                height_m=stations[site]["anemometer_height_m"],
                ground_1km_m=b["ground_m"],
                ground_500m_m=c["ground_m"],
                edge_m=b["edge_m"],
                utm32_m=b["xy_m"],
            )
            assert metadata.setdefault(site, evidence) == evidence
            pairs.append(
                dict(
                    station=site,
                    utc=x["utc"],
                    obs=a["observed"],
                    native=a["projected"],
                    restricted=b["projected"],
                    refined=c["projected"],
                )
            )
    scores = {}
    for site in ("all", *IDS):
        sub = [r for r in pairs if r["station"] == site or site == "all"]
        for d in ("both", "05", "08"):
            rows = [r for r in sub if r["utc"][8:10] == d or d == "both"]
            scores[site + "-" + d] = {m: metrics(rows, m) for m in METHODS}
    return dict(
        sites=metadata,
        delta_bounds=dict(
            max_abs_divergence_after=max(
                r["volume_projection"]["maxAbsDivergenceAfter"]
                for d in result.values()
                for r in d["fields"]
            ),
            max_relative_closure=max(
                r["boundary_relative_closure"]
                for d in result.values()
                for r in d["fields"]
            ),
        ),
        scores=scores,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    here = Path(__file__).resolve().parents[1]
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--network", type=Path, default=here.parent / "WRF/Network/data/stations.json"
    )
    p.add_argument("--data", type=Path, default=here / "data")
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    report = compile_report(a.data, a.network)
    output = a.data / "terrain-score.json"
    if a.write:
        output.write_text(
            json.dumps(report, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
        )
    else:
        assert read(output) == report
    for s in ("all", *IDS):
        scores = report["scores"][s + "-both"]
        z = report["sites"].get(s, {})
        print(
            s,
            [
                round(z[k], 1)
                for k in ("elevation_m", "ground_1km_m", "ground_500m_m")
                if k in z
            ],
            [round(r["nmae"] * 100, 2) for r in scores.values()],
            [round(r["direction_mae_deg"], 1) for r in scores.values()],
        )
