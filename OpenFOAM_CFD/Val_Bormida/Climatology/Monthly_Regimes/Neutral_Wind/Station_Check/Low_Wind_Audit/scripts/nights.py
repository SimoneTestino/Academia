"""Audit full observed nights and the domain of the archived neutral wind response."""
import argparse
from calendar import monthrange
from collections import Counter, defaultdict
import csv
from datetime import datetime, timedelta, timezone
from hashlib import sha256
import io
import json
from pathlib import Path
from statistics import mean
import sys

HERE = Path(__file__).resolve().parent
STATION_CHECK = HERE.parent.parent
sys.path.insert(0, str(STATION_CHECK / "November_Vectors"))
from compare import error_deg, from_deg, moving, nearest_response, omirl, vector
sys.path.insert(0, str(STATION_CHECK.parent / "Inlet_Sensitivity"))
from query import predict

PROJECT = HERE.parents[5]
HOUR = timedelta(hours=1)
PERIODS = ("2024-01", "2026-11")
TEMPERATURES = {"Ferrania": "ME00325", "Cairo": "ME00077", "Montenotte": "ME00075", "Settepani": "ME00214"}


def verified(path, receipt):
    blob = path.read_bytes()
    if sha256(blob).hexdigest() != json.loads(receipt.read_bytes())["sha256"]:
        raise ValueError(f"Source bytes changed: {path.name}")
    return blob


def temperatures(station, month, audit):
    path = audit / "omirl_hourly_temperature" / f"{station}_{month}.csv"
    data = verified(path, path.with_suffix(".json"))
    rows = csv.reader(io.StringIO(data.decode("cp1252")))
    points = {}
    for row in rows:
        if len(row) == 5 and row[-1] == "Sì":
            start, end = [datetime.strptime(t, "%d/%m/%Y %H:%M") for t in row[:2]]
            if end - start != HOUR or start in points or row[3] != "Tutti i dati":
                raise ValueError(f"Invalid source interval: {start}")
            points[start] = float(row[2])
    return points


def soundings(month, folder):
    """Regional profiles at nominal 00 UTC, from the surface to 850 hPa."""
    path = folder / f"ITM00016113-{month}.txt"
    lines = verified(path, path.with_suffix(".json")).decode("ascii").splitlines()
    selected = False
    profiles = {}
    for line in lines:
        if line.startswith("#"):
            station, year, m, d, h, release = line.split()[:6]
            selected = station == "#ITM00016113" and f"{year}-{m}" == month and h == "00"
            if selected:
                stamp = datetime(int(year), int(m), int(d))
                if stamp in profiles:
                    raise ValueError(f"Duplicate sounding at {stamp}")
                profile = {"nominal_utc": stamp.isoformat() + "Z", "release_hhmm_utc": release,
                           "levels_p_ge_850_hpa": []}
                profiles[stamp] = profile
        elif selected:
            p, z, t, direction, speed = [int(line[a:b]) for a, b in ((9, 15), (16, 21), (22, 27), (40, 45), (46, 51))]
            if p >= 85000:
                profile["levels_p_ge_850_hpa"].append({
                    "p_hPa": p / 100, "z_geopotential_m": z if z > -8888 else None,
                    "T_C": t / 10 if t > -8888 else None,
                    "wind_from_deg": direction if direction >= 0 else None,
                    "wind_speed_m_s": speed / 10 if speed >= 0 else None,
                    "reported_surface": line[1] == "1"})
    summaries = {}
    for stamp, profile in profiles.items():
        levels = profile["levels_p_ge_850_hpa"]
        surface = next((level for level in levels if level["reported_surface"] and level["T_C"] is not None), None)
        level925 = next((level for level in levels if level["p_hPa"] == 925 and level["T_C"] is not None), None)
        summaries[stamp] = {"nominal_utc": profile["nominal_utc"], "release_hhmm_utc": profile["release_hhmm_utc"],
                            "sampled_low_levels": len(levels),
                            "T925_minus_surface_C": round(level925["T_C"] - surface["T_C"], 2) if surface and level925 else None}
    return summaries


def mazzucca_rows(opas, offset):
    values = {}
    for row in json.loads(opas.read_bytes()):
        if row["VALIDAZIONE"] == "OPERATORE_PRIMO_LIVELLO" and row["VEL. VENTO"] is not None and row["DIR. VENTO"] is not None:
            timestamp = datetime.strptime(row["STR_DATA_OSSERVAZIONE"], "%d-%m-%Y %H") - offset * HOUR
            if timestamp in values:
                raise ValueError("Duplicate Mazzucca interval")
            values[timestamp] = float(row["VEL. VENTO"]), float(row["DIR. VENTO"]) or 360
    return values


def piedmont(station_code):
    file = PROJECT / "data/raw_data" / f"wind-{station_code}.json"
    values = {}
    for row in json.loads(file.read_bytes())["data"]:
        if row["wind"] is not None:
            timestamp = datetime.fromisoformat(row["date"]).astimezone(timezone.utc).replace(tzinfo=None)
            if timestamp in values:
                raise ValueError("Duplicate Piedmont timestamp")
            bearing = row["wind_direction"]
            values[timestamp] = row["wind"] / 3.6, (bearing or 360) if bearing is not None else None
    return values


def longest_calm(speeds):
    best = streak = 0
    for v in speeds:
        streak = streak + 1 if v is not None and v < .5 else 0
        best = max(best, streak)
    return best


def score(targets, predicted, hours):
    pairs = [(targets[h], predicted[h]) for h in hours if h in predicted and h in targets]
    if not pairs:
        return {"hours": 0}
    error = [p - s for (s, _), (p, _) in pairs]
    angles = [error_deg(d, b) for (s, b), (p, d) in pairs if moving(s, b) and moving(p, d)]
    return {"hours": len(pairs), "bias_m_s": mean(error), "mae_m_s": mean(map(abs, error)),
            "direction_hours": len(angles), "direction_mae_deg": mean(angles) if angles else None,
            "calm_hits": sum(s < .5 and p < .5 for (s, _), (p, _) in pairs),
            "calm_misses": sum(s < .5 <= p for (s, _), (p, _) in pairs),
            "false_calms": sum(p < .5 <= s for (s, _), (p, _) in pairs)}


def field_at_hour(results, utc, pass_wind, valley_wind):
    readings = {}
    for site, (s, b) in (("cadibona", pass_wind), ("mazzucca", valley_wind)):
        if not moving(s, b):
            return {}
        readings[site] = {"hour_start": utc.isoformat() + "Z", "speed_m_s": s, "from_deg": b}
    try:
        response = predict(results, readings)
    except ValueError:
        return {}
    return {name: (x["estimated_speed_m_s"], x["from_true_deg"]) for name, x in response["stations"].items()}


def build(history, audit):
    station_inputs = json.loads((PROJECT / "data/manifest.json").read_bytes())["inputs"]
    runs = STATION_CHECK.parent / "Inlet_Sensitivity/results.json"
    results = json.loads(runs.read_bytes())
    inputs = results["hashes"]
    sites = {"Bergalli": "325", "Mombarcaro": "116"}
    observations = {"mazzucca": "1043.json", **{site: f"wind-{code}.json" for site, code in sites.items()}}
    for site, filename in observations.items():
        key = "data/raw_data/" + filename
        source = station_inputs[key]
        if (source["original_response_sha256"] != inputs[site]
                or sha256((PROJECT / key).read_bytes()).hexdigest() != source["sha256"]):
            raise ValueError(f"Unverified station source: {site}")
    opas = PROJECT / "data/raw_data/1043.json"
    catalogue_path = STATION_CHECK / "November_Vectors/model_catalog.json"
    catalogue = [f for f in json.loads(catalogue_path.read_bytes())["fields"] if f["family"] == "Cadibona"]
    catalogue_dates = {datetime.fromisoformat(f[key].rstrip("Z")).date() for f in catalogue for key in ("utc","selected_utc")}
    targets = {name: {stamp - HOUR: data for stamp, data in piedmont(code).items()} for name, code in sites.items()}
    report = {"design": {"window": "10 one-hour intervals whose UTC starts run from 20:00 to 05:00 inclusive; UTC date of the start labels a night. Only windows wholly within each month.",
        "eligibility": "All nights tabulated before use of model results. Sustained calm: at least three consecutive measured Dego hours below 0.5 m/s. Control: all 10 measured speeds >=0.5 m/s. Mixed retained separately. Missing target hour excludes classification.",
        "partitions": "Nights starting on days 1–14 for development; night of the 15th spans the split and is excluded from grouped metrics. All remaining complete nights comprise retrospective assessment; prior studies have seen these dates. No model fitted here.",
        "scoring": "Dego, Bergalli and Mombarcaro are targets. Use OPAS CET-start as primary; also report comparisons at offsets 0h and 2h. Compare direct Mazzucca with the scaled archived neutral Mazzucca vector on identical supported hours. Night-wide assessment requires support for every hour. Whole-month and day-selected earlier numbers measure different phenomena.",
        "stratification": "Ferrania and Cairo are independent screens at lower elevations; Montenotte and Settepani are horizontally displaced screens at higher elevations. Temperature differences are spatial contrasts, not co-located vertical gradients or a measured surface heat flux.",
        "catalogue_method": "Condition the 36 original neutral transfer functions on the observed Cadibona wind, using the published 22.5-degree sector rule and horizontal complex velocity ratios. This is a scaled reconstruction, not an hourly solve; withhold whole nights that overlap historical catalogue dates from this diagnostic.",
        "screen_test": "Descriptive contingency between higher temperature at Montenotte than Ferrania (two surface stations 206 m apart in elevation) and the concurrent Dego calm flag. No adjustment of cutoff or fitted wind speed. A positive contrast can occur when Dego is ventilated.",
        "piedmont": "Piemonte real-time speeds and bearings are point values sampled at the expiry of the hour. Match the reading at t+1 h to the OMIRL averaging interval [t,t+1 h). The separate four-station overlap also checks the alternative beginning-of-interval pairing.",
        "sounding": "Cuneo–Levaldigi at 44.5392 N, 7.6125 E, approximately 59 km west of Dego. Low-level temperature and wind anchor regional atmospheric context around 00 UTC; the profile does not sample the Bormida cold pool at night.",
        "full_physics_gate": "For a time-dependent stratified field, constrain the initial and incoming wind and potential-temperature profiles and the evolving lower thermal boundary. Establish comparable elevations, timestamps and sensor heights for surface validation. Local heat-flux/temperature-profile uncertainty requires sensitivity bracketing before making a quantitative inference."},
        "sources": {"OMIRL":"https://ambientepub.regione.liguria.it/SiraQualMeteo/script/",
                    "Cairo_Mazzucca":"https://opas.isprambiente.it/ws/val/SV-MAZZUCCA-MONTENOTTE.json",
                    "Piedmont_realtime_support":"https://www.arpa.piemonte.it/rischi_naturali/document/Guida_alla_lettura_dei_dati_dati_in_tempo_reale.pdf#page=1",
                    "IGRA_station":"ITM00016113","IGRA_format":"https://www.ncei.noaa.gov/pub/data/igra/data/igra2-data-format.txt",
                    "IGRA_archive":"https://www.ncei.noaa.gov/pub/data/igra/data/data-por/ITM00016113-data.txt.zip",
                    "sounding_station_operator":"https://www.arpa.piemonte.it/rischi_naturali/document/guida_lettura_radiosondaggio.pdf"},
        "source_sha256": {"neutral_catalogue": sha256(catalogue_path.read_bytes()).hexdigest(), "OPAS_Mazzucca_original": inputs["mazzucca"], "archived_neutral_results": sha256(runs.read_bytes()).hexdigest(),
                          **{k: inputs[k] for k in sites}}, "months": {}}
    for month in PERIODS:
        year, m = map(int, month.split("-"))
        suffix = "2024" if year == 2024 else "2026_11"
        stations = {}
        for site, code in (("Dego", "ME00338"), ("Cadibona", "ME00200")):
            path = history / f"{code}_{suffix}.csv"
            stations[site], report["source_sha256"][path.name] = omirl(path)
        external_screens = {}
        for name, code in (("Stella–Burdone", "ME00334"), ("Monte Settepani", "ME00214")):
            path = audit / "low_wind_neighbors" / f"{code}_{suffix}.csv"
            external_screens[name], report["source_sha256"][path.name] = omirl(path)
        temperatures_by_site = {name: temperatures(code, month, audit) for name, code in TEMPERATURES.items()}
        for code in TEMPERATURES.values():
            path = audit / "omirl_hourly_temperature" / f"{code}_{month}.csv"
            report["source_sha256"][path.name] = sha256(path.read_bytes()).hexdigest()
        sound = soundings(month, audit / "radiosonde")
        sounding_source = audit / "radiosonde" / f"ITM00016113-{month}.txt"
        report["source_sha256"][sounding_source.name] = sha256(sounding_source.read_bytes()).hexdigest()
        calendar_days = monthrange(year, m)[1]
        dego, forcing = stations["Dego"], stations["Cadibona"]
        target_by_name = {"Dego": dego, **targets}
        nights, hours_by_partition = [], defaultdict(list)
        catalogue_hours = defaultdict(list)
        catalogue_predictions = {}
        for h, (speed, bearing) in forcing.items():
            if h.month != m or not moving(speed,bearing):
                continue
            response = nearest_response(catalogue, bearing, "boundary")
            if response is not None:
                local = vector(speed, bearing) * response
                catalogue_predictions[h] = (float(abs(local)), float(from_deg(local)))
        episode_counts = defaultdict(Counter)
        maz_by_shift = {shift: mazzucca_rows(opas, shift) if year == 2026 else {} for shift in range(3)}
        fields = {}
        for shift, measured in maz_by_shift.items():
            f = {name: {} for name in target_by_name}
            for h in measured.keys() & forcing.keys():
                for name, x in field_at_hour(results, h, forcing[h], measured[h]).items():
                    f[name][h] = x
            fields[shift] = f
        for day in range(1, calendar_days):
            start = datetime(year, m, day, 20)
            hh = [start + n * HOUR for n in range(10)]
            partition = "development" if day <= 14 else "straddles_split" if day == 15 else "retrospective_assessment"
            speeds = [dego[h][0] if h in dego else None for h in hh]
            calm = [v is not None and v < .5 for v in speeds]
            streak = longest_calm(speeds)
            category = "incomplete" if None in speeds else "sustained_calm" if streak >= 3 else "control" if not any(calm) else "mixed"
            episode_counts[partition][category] += 1
            if category != "incomplete":
                hours_by_partition[partition].extend(hh)
                if not any(h.date() in catalogue_dates for h in hh):
                    catalogue_hours[partition].extend(hh)
            temps = {}
            for name, series in temperatures_by_site.items():
                values = [series[h] for h in hh if h in series]
                temps[name] = {"hours": len(values), "end_minus_start_C": round(values[-1]-values[0], 2) if len(values) == 10 else None}
            low, high = temperatures_by_site["Ferrania"], temperatures_by_site["Montenotte"]
            contrasts = [high[h] - low[h] for h in hh if h in high and h in low]
            nights.append({"start_utc": start.isoformat() + "Z", "partition": partition, "observed_class": category,
                "dego_calm_hours": sum(calm), "longest_consecutive_dego_calm_hours": streak,
                "dego_hours": sum(v is not None for v in speeds),
                "dego_mean_speed_m_s": mean(speeds) if None not in speeds else None,
                "cadibona_mean_speed_m_s": mean(forcing[h][0] for h in hh) if all(h in forcing for h in hh) else None,
                "mazzucca_mean_speed_m_s": mean(maz_by_shift[1][h][0] for h in hh) if all(h in maz_by_shift[1] for h in hh) else None,
                "cadibona_hours": sum(h in forcing for h in hh),
                "mazzucca_hours": sum(h in maz_by_shift[1] for h in hh),
                "independent_wind_hours": {k:sum(h in v for h in hh) for k,v in {**targets, **external_screens}.items()},
                "regional_screen_wind_m_s": {name: mean(series[h][0] for h in hh) if all(h in series for h in hh) else None for name,series in external_screens.items()},
                "pass_catalogue_hours_in_support": sum(h in catalogue_predictions for h in hh),
                "overlaps_catalogue_date": any(h.date() in catalogue_dates for h in hh),
                "supported_neutral_hours": sum(h in fields[1]["Dego"] for h in hh), "screen_temperatures":temps,
                "montenotte_minus_ferrania": {"mean_C":mean(contrasts) if contrasts else None,"warmer_aloft_proxy_hours":sum(x>0 for x in contrasts),"paired_hours":len(contrasts)},
                "cuneo_midnight_sounding": sound.get(hh[4])})
        metrics = {}
        for shift, by_name in fields.items():
            metrics[shift] = {}
            for phase, hours in hours_by_partition.items():
                metrics[shift][phase] = {}
                for name, obs in target_by_name.items():
                    shared = [h for h in hours if h in by_name[name]]
                    metrics[shift][phase][name] = {
                        "mazzucca_all_measured": score(obs, maz_by_shift[shift], hours),
                        "mazzucca_matched": score(obs, maz_by_shift[shift], shared),
                        "neutral_matched": score(obs, by_name[name], shared)}
        contrast_table = {}
        low, high = temperatures_by_site["Ferrania"], temperatures_by_site["Montenotte"]
        for phase, hours in hours_by_partition.items():
            events = [(high[h] > low[h], dego[h][0] < .5) for h in hours if h in high and h in low]
            counts = Counter(events)
            contrast_table[phase] = {
                "n": len(events),
                "upper_warmer_and_calm": counts[True, True], "upper_warmer_and_windy": counts[True, False],
                "upper_cooler_or_equal_and_calm": counts[False, True], "upper_cooler_or_equal_and_windy": counts[False, False]}
        pass_diagnostic = {}
        for phase, hours in catalogue_hours.items():
            shared = [h for h in hours if h in catalogue_predictions]
            pass_diagnostic[phase] = {"paired_nightly_hours": len(hours),
                "raw_pass_matched": score(dego, forcing, shared), "neutral_matched": score(dego, catalogue_predictions, shared)}
        examples = {}
        for phase in ("development", "retrospective_assessment"):
            examples[phase] = {}
            for category in ("sustained_calm", "control"):
                candidates = [i["start_utc"] for i in nights if i["partition"]==phase and i["observed_class"]==category
                              and i["cuneo_midnight_sounding"] and not i["overlaps_catalogue_date"]]
                examples[phase][category] = candidates[0] if candidates else None
        report["months"][month] = {"nights":nights, "first_eligible_nights_by_group_with_sonde":examples,
            "pass_neutral_catalogue_diagnostic": pass_diagnostic, "temperature_contrast_and_observed_calm": contrast_table, "observed_episode_counts":episode_counts, "wind_scores_by_opas_offset_hours":metrics}
    return report


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("hourly_archive", type=Path)
    cli.add_argument("audit_cache", type=Path)
    cli.add_argument("--out", type=Path, default=HERE.parent / "data/nights.json")
    args = cli.parse_args()
    args.out.write_text(json.dumps(build(args.hourly_archive, args.audit_cache), indent=2, allow_nan=False) + "\n")
