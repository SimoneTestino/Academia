"""Check the published observation tables and cross-product temporal accounting offline."""
from calendar import monthrange
from collections import Counter
from datetime import datetime
import json
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"


def read(name):
    return json.loads((DATA / (name + ".json")).read_bytes())


def check(condition, message):
    if not condition:
        raise ValueError(message)


def verify():
    monthly = read("raw-audit")["monthly"]
    for month, cohort in monthly.items():
        paired = []
        for site, site_data in cohort["stations"].items():
            for kind in ("all", "paired"):
                item = site_data[kind]
                check(sum(item["exact_tenths"][:5]) == item["calm_lt_0_5"], f"Wrong threshold in {site} {month}")
                check(sum(item["speed_bands"]) == item["hours"], f"Partition lost hours in {site} {month}")
                check(item["hours"] <= cohort["expected_hours"], f"Excess hours in {site} {month}")
            paired.append(site_data["paired"]["hours"])
        check(len(set(paired)) == 1, f"Paired denominators differ in {month}")
    episodes = read("nights")["months"]
    for month, result in episodes.items():
        year, number = map(int, month.split("-"))
        windows = result["nights"]
        dates = [datetime.fromisoformat(w["start_utc"].rstrip("Z")) for w in windows]
        check(dates == [datetime(year, number, d, 20) for d in range(1, monthrange(year, number)[1])],
              f"Missing, duplicate or off-hour night in {month}")
        for phase, counts in result["observed_episode_counts"].items():
            group = [w for w in windows if w["partition"] == phase]
            check(Counter(w["observed_class"] for w in group) == counts, f"Episode counts differ in {phase}")
            for w in group:
                if w["dego_hours"] < 10:
                    label = "incomplete"
                elif w["longest_consecutive_dego_calm_hours"] >= 3:
                    label = "sustained_calm"
                else:
                    label = "control" if w["dego_calm_hours"] == 0 else "mixed"
                check(w["observed_class"] == label, f"Wrong classification in {w['start_utc']}")
        for offsets in result["wind_scores_by_opas_offset_hours"].values():
            for phase in offsets.values():
                for metrics in phase.values():
                    check(metrics["mazzucca_matched"]["hours"] == metrics["neutral_matched"]["hours"],
                          "Unequal baseline and neutral support")
    coincident = read("simultaneous")["by_bergalli_sample"]
    for runs in coincident.values():
        sizes = {r["hours"] for r in runs["common_to_all_opas_offsets"].values()}
        check(len(sizes) == 1, "Different hours in common-support clock comparison")
        for record in runs["per_opas_offset"].values():
            check(min(sizes) <= record["hours"], "Common-support sample exceeds its parent")
            check(sum(n["hours"] == 10 for n in record["available_nights"]) == record["complete_10_hour_nights"],
                  "Incomplete night counted as complete")
            check(record["all_four_below_0_5"] <= min(record["calm_hours_by_station"].values()), "Calm intersection invalid")
    regional = read("regional-wind")
    check(regional["valid_speed_station_hours"] == sum(x["valid_speed_hours"] for s in regional["stations"].values()
                                                      for x in s["periods"].values()), "OMIRL station-hour total")
    for station in read("piemonte-daily")["stations"].values():
        check(station["full_period"]["accepted_days"] == sum(p["accepted_days"] for p in station["by_month"].values()),
              "Piemonte station-day total")
    print(f"{len(monthly)} monthly cohorts and {sum(len(x['nights']) for x in episodes.values())} calendar nights checked.")


if __name__ == "__main__":
    verify()
