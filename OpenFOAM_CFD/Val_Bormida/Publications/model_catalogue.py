"""Reproduce the air-quality page's case catalogue from the published wind and stack results."""
import argparse
import json
from pathlib import Path


def build(regimes, wind, stack):
    months = {row["month"]: row for row in regimes["months"]}
    cases = []
    for row in wind["cases"]:
        month, rank = row["month"], row["rank"]
        case_id = f"M{month:02d}-R{rank}"
        if row["id"] != case_id or row["status"] != "solved_neutral_wind":
            raise ValueError(f"Unsolved or mismatched wind case: {case_id}")
        period = months[month]
        regime = next(r for r in period["regimes"] if r["rank"] == rank)
        if regime["wind_class"] != row["wind_class"]:
            raise ValueError(f"Inconsistent observed regime: {case_id}")
        pass_hour, valley_hour = row["cadibona"], row["dego"]
        cases.append(dict(
            id=case_id, month=month, rank=rank, sector=row["wind_class"],
            utc=row["utc_start"], primaryUtc=row["selected_utc_start"],
            hours=regime["wind_hours"], classified=period["classified_wind_hours"],
            inletSpeed=pass_hour["observed_speed_m_s"], inletBearing=pass_hour["observed_from_deg"],
            observed=valley_hour["observed_speed_m_s"], simulated=valley_hour["model_speed_m_s"],
            velocitySha256=row["velocity_sha256"],
        ))
    if sorted((r["month"], r["rank"]) for r in cases) != [(m,r) for m in range(1,13) for r in range(1,4)]:
        raise ValueError("Expected three representative wind cases per month")
    profiles = {}
    for name in ("fine", "coarse", "isothermal"):
        sample = max(stack[name], key=lambda s: s["time_s"])
        profiles[name] = dict(
            cells=sample["cells"], outletC=stack["ambient_C"] if name=="isothermal" else stack["exit_C"],
            ambientC=stack["ambient_C"], speed=stack["exit_speed_m_s"],
            heights=sample["sample_z_agl_m"], temperatures=sample["near_axis_temperature_C"],
            velocities=sample["near_axis_vertical_speed_m_s"], radialOffset=sample["radial_sampling_m"],
            time=sample["time_s"],
        )
    return dict(wind=cases, stack=profiles)


def serialize(data):
    return json.dumps(data, allow_nan=False, separators=(",", ":")) + "\n"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("regimes", type=Path, help="monthly-regimes.json")
    parser.add_argument("wind", type=Path, help="Neutral_Wind/assets/index.json")
    parser.add_argument("stack", type=Path, help="Industrial_Stack/reference.json (or rebuilt verification.json)")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(serialize(build(*(json.loads(p.read_bytes()) for p in (args.regimes, args.wind, args.stack)))))
