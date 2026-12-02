"""Recover the actual alternative hour from the five-year ARPAL weather catalogue."""

from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
BASIN = HERE.parent
CLIMATOLOGY = Path("climatology/monthly_regimes/monthly-regimes.json")
MONTHLY = next(
    (
        root / CLIMATOLOGY
        for root in (BASIN.parent, BASIN.parents[1])
        if (root / CLIMATOLOGY).is_file()
    ),
    None,
)


def forcing():
    if MONTHLY is None:
        raise FileNotFoundError(CLIMATOLOGY)
    catalogue = json.loads(MONTHLY.read_bytes())
    # Choose the February class with a simultaneously observed south-easterly at both stations.
    february = next(m for m in catalogue["months"] if m["month"] == 2)
    regime = next(r for r in february["regimes"] if r["wind_class"] == "SE")
    hour = regime["representative"]
    base = json.loads((BASIN / "forcing.json").read_bytes())["forcing"]
    if not (
        hour["from_deg"] == hour["cadibona_from_deg"] == 135
        and hour["cadibona_speed_m_s"] > 0
    ):
        raise ValueError(
            "The archived February observation for the opposed-inflow experiment has changed."
        )
    return {
        "forcing": {
            **base,
            "utc": hour["utc_start"],
            "from_deg": hour["cadibona_from_deg"],
            "speed_m_s": hour["cadibona_speed_m_s"],
            "scope": "One simultaneous observed south-easterly at Cadibona and Dego. Applied at the open boundary for an isothermal potential-flow sensitivity on the outer terrain.",
        },
        "dego": hour,
        "classified_month_fraction": regime["share_of_classified"],
        "local_case_id": f"M02-R{regime['rank']}",
    }


if __name__ == "__main__":
    (HERE / "forcing.json").write_text(
        json.dumps(forcing(), indent=2, allow_nan=False) + "\n"
    )
