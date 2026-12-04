"""Match observed hour labels across Dego, the pass, Mazzucca and Bergalli in November."""
import argparse
from datetime import datetime
import json
from pathlib import Path
from statistics import median

from nights import HERE, HOUR, PROJECT, omirl, piedmont


def opas_speed(offset):
    points = {}
    for row in json.loads((PROJECT / "data/raw_data/1043.json").read_bytes()):
        if row["VALIDAZIONE"] != "OPERATORE_PRIMO_LIVELLO" or row["VEL. VENTO"] is None:
            continue
        t = datetime.strptime(row["STR_DATA_OSSERVAZIONE"], "%d-%m-%Y %H") - offset * HOUR
        if t in points or float(row["VEL. VENTO"]) < 0:
            raise ValueError(f"Duplicated hour or negative OPAS speed at {t}")
        points[t] = float(row["VEL. VENTO"])
    return points


def summary(hours, series):
    return {"hours": len(hours), "first_utc": hours[0].isoformat() + "Z" if hours else None,
            "last_utc": hours[-1].isoformat() + "Z" if hours else None,
            "calm_hours_by_station": {s: sum(station[t] < .5 for t in hours) for s, station in series.items()},
            "median_m_s": {s: median(station[t] for t in hours) if hours else None for s, station in series.items()},
            "all_four_below_0_5": sum(all(station[t] < .5 for station in series.values()) for t in hours),
            "dego_and_mazzucca_below_0_5": sum(series["Dego"][t] < .5 and series["Mazzucca"][t] < .5 for t in hours)}


def night_windows(series, shared):
    nights = []
    for day in range(1, 30):
        start = datetime(2026, 11, day, 20)
        hours = [start + n * HOUR for n in range(10) if start + n * HOUR in shared]
        if hours:
            nights.append({"date_of_start_utc": start.date().isoformat(), **summary(hours, series)})
    return {"complete_10_hour_nights": sum(row["hours"] == 10 for row in nights), "available_nights": nights}


def build(history):
    series = {}
    for name, code in (("Dego", "ME00338"), ("Cadibona", "ME00200")):
        points, _ = omirl(history / f"{code}_2026_11.csv")
        series[name] = {t: value[0] for t, value in points.items()}
    piemontese = piedmont("325")
    report = {"scope": "Nominal UTC-hour overlaps for November 2026, Ligurian hourly averages and unvalidated Piemonte wind sampled at the expiry of the hour. The sampled speed is a point reading, not an hourly mean. An all-site comparison tests co-occurrence of recorded low values at these different temporal supports.",
              "source": "https://www.arpa.piemonte.it/rischi_naturali/document/Guida_alla_lettura_dei_dati_dati_in_tempo_reale.pdf#page=1",
              "opas_offsets": "Subtract 0, 1 or 2 h from OPAS hour labels. 1 h assumes CET and hour start in November; 2 h assumes CET and hour end.",
              "bergalli_alignment": "Primary: compare Bergalli sample at t+1h with the OMIRL average [t,t+1h). Sensitivity: compare the Piemonte reading at t instead.",
              "night": "Ten consecutive hourly starts 20:00–05:00 UTC; both dates must lie within November. Summary covers identical UTC interval starts for all instruments.",
              "by_bergalli_sample": {}}
    for alignment, lag in (("end_of_interval", 1), ("start_of_interval", 0)):
        rows = {"per_opas_offset": {}, "common_to_all_opas_offsets": {}}
        series["Bergalli"] = {t - lag * HOUR: val[0] for t, val in piemontese.items()}
        common = series["Dego"].keys() & series["Cadibona"].keys() & series["Bergalli"].keys()
        invariant = set(common)
        for shift in range(3):
            invariant.intersection_update(opas_speed(shift))
        for shift in range(3):
            network = {**series, "Mazzucca": opas_speed(shift)}
            hours = sorted(common.intersection(network["Mazzucca"]))
            rows["per_opas_offset"][shift] = {**summary(hours, network), **night_windows(network, set(hours))}
            robust = sorted(invariant)
            rows["common_to_all_opas_offsets"][shift] = {**summary(robust, network), **night_windows(network, invariant)}
        report["by_bergalli_sample"][alignment] = rows
    ferrere = json.loads((HERE.parent / "data/ferrere.json").read_bytes())
    wind = ferrere["series"]["winddata"]["wspeed"]
    chart = ferrere["public_30_day_chart"]
    if (wind["last_station_clock"] >= "2026-11" or chart["response"]["data"] != []
            or "2026-11-04" not in chart["request"] or "2026-12-04" not in chart["request"]):
        raise ValueError("Ferrere coverage has changed; recompute the five-station overlap")
    report["five_station_network"] = {"fifth_station": "Cairo–Strada Ferrere",
        "common_november_hours_in_recovered_products": 0, "complete_nights": 0,
        "minute_series_last_station_clock": wind["last_station_clock"],
        "chart_request": chart["request"],
        "scope": "The preserved Cumulus minute series ends in June. The newer station chart returned no records for the displayed 4 November to 4 December 30-day window. These captures do not establish that the station made no observations in November."}
    return report


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive", type=Path)
    cli.add_argument("--out", type=Path, default=HERE.parent / "data/simultaneous.json")
    args = cli.parse_args()
    args.out.write_text(json.dumps(build(args.archive), indent=2, allow_nan=False) + "\n")
