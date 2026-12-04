"""Simultaneous 2024 observations at Saliceto–Bergalli and four regional OMIRL sites."""
import argparse
import csv
from collections import Counter
from datetime import datetime, timedelta
from hashlib import sha256
import io
import json
import math
from pathlib import Path
from statistics import mean, median

from raw_audit import read_export

HOUR = timedelta(hours=1)
LIGURIA = {"Dego": "ME00338", "Cadibona": "ME00200", "Stella–Burdone": "ME00334", "Monte Settepani": "ME00214"}


def liguria(history, neighbors):
    streams, hashes, dego_bearing = {}, {}, {}
    for station, code in LIGURIA.items():
        path = (history if station in ("Dego", "Cadibona") else neighbors) / (code + "_2024.csv")
        channels, meta = read_export(path, code)
        streams[station] = {timestamp: value / 10 for timestamp, value in channels["speed"].items()}
        hashes[path.name] = meta["source_sha256"]
        if station == "Dego":
            dego_bearing = {t: v for t, v in channels["bearing"].items() if 0 < v <= 360}
    return streams, hashes, dego_bearing


def summary(hours, streams):
    rows = {}
    for site, values in streams.items():
        sample = [values[t] for t in hours]
        rows[site] = {"low_hours": sum(v < .5 for v in sample),
                      "mean_m_s": round(mean(sample), 4) if sample else None,
                      "median_m_s": median(sample) if sample else None}
    target_and_neighbor = Counter((streams["Dego"][t] < .5, streams["Bergalli"][t] < .5) for t in hours)
    return {"shared_hours": len(hours), "stations": rows,
            "low_value_coincidence": {"both": target_and_neighbor[True, True], "only_Dego": target_and_neighbor[True, False],
                                      "only_Bergalli": target_and_neighbor[False, True], "neither": target_and_neighbor[False, False]},
            "all_five_low_hours": sum(all(station[t] < .5 for station in streams.values()) for t in hours)}


def aligned_network(streams, piedmont, end_shift):
    shifted = {t - end_shift * HOUR: value for t, value in piedmont.items()}
    network = {**streams, "Bergalli": shifted}
    shared = set.intersection(*(set(data) for data in network.values()))
    stamps = sorted(t for t in shared if t.year == 2024)
    halves = {"January–June": summary([t for t in stamps if t.month <= 6], network),
              "July–December": summary([t for t in stamps if t.month >= 7], network)}
    for name, result in halves.items():
        cohort = [t for t in stamps if (t.month <= 6) == (name == "January–June")]
        for site in ("Bergalli", "Dego"):
            histogram = Counter(network[site][t] for t in cohort)
            result["stations"][site]["counts_exactly_0p0_through_1p0_m_s_by_tenth"] = [
                histogram[i / 10] for i in range(11)]
        # Keep clock support identical. A speed stratum at another site does not match seasons or stability.
        bands = {}
        for label, lo, hi in (("below_0p5", 0, .5), ("0p5_to_1", .5, 1),
                              ("1_to_2", 1, 2), ("at_least_2", 2, float("inf"))):
            bucket = [t for t in cohort if lo <= network["Bergalli"][t] < hi]
            bands[label] = {"shared_hours": len(bucket), "dego_low_hours": sum(streams["Dego"][t] < .5 for t in bucket)}
        result["dego_while_Bergalli_in_speed_band_m_s"] = bands
    monthly = {f"2024-{m:02}": summary([t for t in stamps if t.month == m], network) for m in range(1, 13)}
    pair_hours = sorted(t for t in (streams["Dego"].keys() & shifted.keys()) if t.year == 2024)

    def paired_period(period):
        table = Counter((streams["Dego"][t] < .5, shifted[t] < .5) for t in period)
        return {"hours": len(period), "dego_low": table[True, True] + table[True, False],
                "bergalli_low": table[True, True] + table[False, True], "both_low": table[True, True]}
    local_pair = {"year": paired_period(pair_hours),
                  "semesters": {"January–June": paired_period([t for t in pair_hours if t.month <= 6]),
                                "July–December": paired_period([t for t in pair_hours if t.month >= 7])},
                  "months": {f"2024-{m:02}": paired_period([t for t in pair_hours if t.month == m]) for m in range(1, 13)}}
    nights = []
    for day in range(1, 31):
        start = datetime(2024, 1, day, 20)
        window = [start + n * HOUR for n in range(10)]
        matched = [t for t in window if t in shared]
        results = summary(matched, network)
        dego = streams["Dego"]
        longest = run = 0
        for t in window:
            run = run + 1 if t in dego and dego[t] < .5 else 0
            longest = max(longest, run)
        n_dego = sum(t in dego for t in window)
        low = sum(dego[t] < .5 for t in window if t in dego)
        label = "incomplete" if n_dego < 10 else "sustained_calm" if longest >= 3 else "control" if low == 0 else "mixed"
        nights.append({"start_utc": start.isoformat() + "Z", "dego_class": label, "dego_valid_hours": n_dego,
                       "network_complete": len(matched) == 10,
                       "available_hours_by_site": {s: sum(t in data for t in window) for s, data in network.items()}, **results})
    return {"Dego_Bergalli_pair": local_pair, "year": summary(stamps, network), "semesters": halves, "months": monthly,
            "january_nights": nights, "complete_five_site_january_nights": sum(x["network_complete"] for x in nights)}


def add_january_temperature(report, temperatures, shift):
    for row in report["january_nights"]:
        start = datetime.strptime(row["start_utc"], "%Y-%m-%dT%H:%M:%SZ")
        keys = [start + (i + shift) * HOUR for i in range(10)]
        vals = [temperatures[t] for t in keys if t in temperatures]
        row["bergalli_screen_temperature"] = {"available_hours": len(vals),
            "mean_C": round(mean(vals), 3) if len(vals) == 10 else None,
            "last_minus_first_C": round(vals[-1] - vals[0], 3) if len(vals) == 10 else None}


def daily_check(values, neighbors, shift):
    """Compare complete 24-point daily means with the independently reported daily product."""
    from neighbors import verified_json
    from math import sqrt

    hourly = {t - shift * HOUR: value for t, value in values.items()}
    daily, receipt = verified_json(neighbors / "bergalli-2024-1.json")
    if daily["count"] != len(daily["results"]) or daily["next"]:
        raise ValueError("Unexpected pagination in the 2024 daily source")
    errors = []
    for row in daily["results"]:
        day = datetime.fromisoformat(row["data"])
        flags = row["vclasse"] or ""
        if row["vmedia"] is None or len(flags) != 6 or flags[0] not in "AM" or flags[1] not in "0Z":
            continue
        if not row["fk_id_punto_misura_meteo"].endswith("/PIE-004201-900/") or day.year != 2024:
            raise ValueError("Wrong daily site or year")
        hours = [day + i * HOUR for i in range(24)]
        if all(t in hourly for t in hours):
            errors.append(mean(hourly[t] for t in hours) - row["vmedia"])
    return {"days_with_24_hourly_readings_and_accepted_daily_vmedia": len(errors),
            "average_of_hourly_minus_provider_daily_bias_m_s": round(mean(errors), 4) if errors else None,
            "mae_m_s": round(mean(map(abs, errors)), 4) if errors else None,
            "rmse_m_s": round(sqrt(mean(x * x for x in errors)), 4) if errors else None,
            "daily_sha256": receipt["sha256"],
            "scope": "A diagnostic of agreement with independent daily processing; closeness cannot establish a clock convention or an hourly averaging interval."}


def load_product(directory):
    labels = {"Velocita' vento (vettoriale) (m/s)": "speed",
              "Direzione vento (vettoriale) (gradi)": "direction",
              "Temperatura dell'aria (gradi)": "temperature"}
    result, info, uncertain_speed = {}, {}, {}
    for path in sorted(directory.glob("*.csv")):
        body = path.read_bytes()
        rows = iter(csv.reader(io.StringIO(body.decode("cp1252"))))
        header = {}
        for record in rows:
            if record == ["data", "ora (UTC)", "valore", "flag validazione"]:
                break
            if len(record) == 2:
                header[record[0]] = record[1].strip()
        if (header.get("Denominazione") != "BERGALLI" or header.get("Parametro") not in labels
                or header.get("Periodo richiesto") != "2024-01-01 / 2024-12-31"
                or header.get("UTM X") != "434957 m" or header.get("UTM Y") != "4917579 m"):
            raise ValueError(f"Unexpected station, period or product in {path.name}")
        field = labels[header["Parametro"]]
        if field in result:
            raise ValueError("Repeated station variable")
        accepted, uncertain, counts, blanks, times = {}, {}, Counter(), Counter(), set()
        for row in rows:
            if len(row) == 1 and row[0].startswith("Elaborato il "):
                continue
            if len(row) != 4:
                raise ValueError(f"Unexpected CSV data row: {row}")
            day, hour, raw, flag = [s.strip() for s in row]
            t = datetime.strptime(day + " " + hour, "%d/%m/%Y %H:%M")
            if t.minute or t.year != 2024 or t in times or flag not in ("0", "Z", "*", "Y"):
                raise ValueError(f"Time or quality code mismatch at {t}: {flag!r}")
            times.add(t)
            counts[flag] += 1
            if not raw or raw == "-":
                blanks[flag] += 1
                continue
            value = float(raw)
            if not math.isfinite(value) or (field == "speed" and value < 0) or (field == "direction" and not 0 <= value <= 360):
                raise ValueError(f"Unexpected physical value at {t}: {value}")
            (accepted if flag in ("0", "Z") else uncertain)[t] = value
        if len(times) != 366 * 24:
            raise ValueError(f"Expected all UTC slots including leap day: {field}")
        result[field] = accepted
        if field == "speed":
            uncertain_speed = uncertain
        info[field] = {"parameter": header["Parametro"], "source_sha256": sha256(body).hexdigest(),
                       "expected_utc_slots": 8784, "rows_by_flag": dict(sorted(counts.items())),
                       "blank_or_missing_by_flag": dict(sorted(blanks.items())), "regular_numbers": len(accepted),
                       "uncertain_numbers": len(uncertain), "regular_min": min(accepted.values(), default=None),
                       "regular_max": max(accepted.values(), default=None),
                       "uncertain_below_0p5": sum(x < .5 for x in uncertain.values()) if field == "speed" else None}
    if set(result) != set(labels.values()):
        raise ValueError("Request the speed, direction and air temperature for Bergalli")
    return result, info, uncertain_speed


def build(directory, history, neighbors):
    piedmont, source, uncertain_speed = load_product(directory)
    streams, hashes, dego_bearing = liguria(history, neighbors)
    hist = {}
    for label, shift in (("primary_end", 1), ("sensitivity_start", 0)):
        result = aligned_network(streams, piedmont["speed"], shift)
        add_january_temperature(result, piedmont["temperature"], shift)
        result["daily_consistency"] = daily_check(piedmont["speed"], neighbors, shift)
        with_uncertain = {**piedmont["speed"], **uncertain_speed}
        all_pairs = {(t - shift * HOUR): value for t, value in with_uncertain.items()
                     if (t - shift * HOUR).year == 2024 and (t - shift * HOUR) in streams["Dego"]}
        sensitivity = {}
        for name, first_half in (("January–June", True), ("July–December", False)):
            selected = [t for t in all_pairs if (t.month <= 6) == first_half]
            sensitivity[name] = {"shared_hours": len(selected), "bergalli_low": sum(all_pairs[t] < .5 for t in selected),
                                 "dego_low": sum(streams["Dego"][t] < .5 for t in selected)}
        result["Dego_Bergalli_pair_including_uncertain_Bergalli_speed"] = sensitivity
        angles = {"January–June": [], "July–December": []}
        for t, speed in streams["Dego"].items():
            stamp = t + shift * HOUR
            if (speed >= .5 and t in dego_bearing and piedmont["speed"].get(stamp, -1) >= .5 and
                    stamp in piedmont["direction"]):
                name = "January–June" if t.month <= 6 else "July–December"
                angles[name].append(abs((dego_bearing[t] - piedmont["direction"][stamp] + 180) % 360 - 180))
        result["observed_direction_difference_Dego_Bergalli"] = {
            name: {"paired_moving_hours": len(angles), "median_absolute_degrees": median(angles) if angles else None}
            for name, angles in angles.items()}
        hist[label] = result
    legend = directory / "legenda_hh.pdf"
    if not legend.is_file():
        raise ValueError("Required source-specific legend not found")
    return {"period": "2024-01-01/2024-12-31", "attribution": "Dati forniti dall’Agenzia Regionale per la Protezione Ambientale del Piemonte",
            "station": "Saliceto–Bergalli, 004201900 (PIE-004201-900), 385 m ASL. Historical CSV header: UTM X 434957 m, UTM Y 4917579 m, datum unspecified. Use the independent ARPA WGS84 inventory for spatial sampling.",
            "source": "https://webgis.arpa.piemonte.it/radar/open-scripts/richiesta_dati_hh.php",
            "terms": "https://www.arpa.piemonte.it/scheda-informativa/richieste-dati",
            "legend": {"file": "legenda_hh.pdf", "sha256": sha256(legend.read_bytes()).hexdigest(),
                       "pages": "1–2", "wind": "Speed in m/s and direction from true north sampled at the expiry of the UTC hour; temperature sampled at the same deadline in degrees Celsius.",
                       "quality": "Automatic validation. Retain regular numeric values from flags 0 and Z. Report blank and uncertain (* or Y) observations separately."},
            "definition": "Pair the Piemonte point reading at t+1 h with Ligurian hourly averages starting at t (sensitivity: use the Piemonte value stamped t). Restrict to the same five observed intervals. For Bergalli <0.5 m/s denotes a subthreshold point reading, not ten or sixty minutes of calm. The calendar semesters sample different weather.",
            "primary_temperature": "January temperature readings use matching UTC endpoints independently of five-site speed coverage; end-minus-first uses ten values. Cross-station directional differences use accepted, measurable bearings and both speeds at least 0.5 m/s. They compare two observing sites, not a model against observations.",
            "source_digests_by_channel": source, "omirl_sha256": hashes, "matched": hist}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("bergalli_cache", type=Path, help="Isolated directory with three annual CSVs and their PDF legend")
    cli.add_argument("hourly_archive", type=Path)
    cli.add_argument("neighbor_archive", type=Path)
    cli.add_argument("--out", type=Path, default=Path(__file__).resolve().parents[1] / "data/bergalli-2024.json")
    args = cli.parse_args()
    args.out.write_text(json.dumps(build(args.bergalli_cache, args.hourly_archive, args.neighbor_archive),
                                   indent=2, allow_nan=False, ensure_ascii=False) + "\n")
