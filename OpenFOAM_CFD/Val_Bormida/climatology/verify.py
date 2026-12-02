"""Audit seasonal/diurnal aggregation and optional comparisons to the historical release."""

import argparse
import json

from acquire import CACHE, HERE


def read(path):
    return json.loads(path.read_bytes())


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--historical",
        action="store_true",
        help="Require every archived yearly source hash and aggregate",
    )
    cli.add_argument(
        "--paired",
        action="store_true",
        help="Also check November 2026 station-model comparisons",
    )
    opt = cli.parse_args()
    doc = read(CACHE / "wind-history.json")
    ref = read(HERE / "reference.json")
    for code, station in doc["stations"].items():
        overall = station["overall"]
        stored = ref["stations"][code]
        assert (
            overall["expected"] == 43824
            and 0
            <= overall["eligible_direction"]
            <= overall["valid_speed"]
            <= overall["expected"]
        )
        assert sum(overall["sector_hours"]) == overall["eligible_direction"]
        for field in ["by_month", "by_season", "by_hour_utc"]:
            assert (
                sum(s["eligible_direction"] for s in station[field].values())
                == overall["eligible_direction"]
            )
        if opt.historical:
            assert overall == stored["overall"]
            assert {
                k: v["sha256"] for k, v in station["archive_audit"].items()
            } == stored["annual_source_sha256"]
        if opt.paired:
            p = read(CACHE / "november-check.json")["stations"][code]
            assert p["observed_speed_hours"] == 720
            for key, case in p["scenarios"].items():
                n = case["conditional_observations"]["OPAS_reported_as_CET"]
                if opt.historical:
                    assert p["sha256"] == stored["november_csv_sha256"]
                    assert (
                        abs(case["model"]["speed"] - stored["november_model_m_s"][key])
                        < 1e-8
                    )
                    assert {"n": n["n"], "median_m_s": n["median_m_s"]} == stored[
                        "november_observed_under_CET"
                    ][key]
        print(
            station["name"], overall["eligible_direction"], "directional observations"
        )
