"""What the two public station interfaces supplied for the six-day experiment."""

import argparse
import hashlib
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import parse_qs, urlparse

from window import HERE, read, require, save


def receipt(source, short):
    f = source / (short + ".json")
    r = read(source / (short + ".receipt.json"))
    require(
        datetime.fromisoformat(r["utc"]).date().isoformat() == "2026-12-17",
        "Snapshot date",
    )
    require(
        r["sha256"] == hashlib.sha256(f.read_bytes()).hexdigest(), "Archive checksum"
    )
    return read(f), r


def inventory(cache, project):
    previous = read(
        project
        / "Climatology/Monthly_Regimes/Neutral_Wind/Station_Check/Low_Wind_Audit/data/ferrere.json"
    )
    folder = cache / "ferrere"
    attachments = {}
    for name in (
        "websitedata",
        "graphconfig",
        "winddata",
        "wdirdata",
        "alldailywinddata",
    ):
        value, ref = receipt(folder, name)
        past = previous["source_files"][name]
        require(
            past["sha256"] == ref["sha256"] and ref["url"] == past["url"],
            "Cumulus has new data",
        )
        if name == "websitedata":
            require(
                value["location"] == previous["station"]["location"], "Wrong station"
            )
        if name == "graphconfig":
            require(value["wind"]["units"] == "km/h", "Wind units")
        attachments[name] = ref
    speeds = read(folder / "winddata.json")["wspeed"]
    dirs = read(folder / "wdirdata.json")["avgbearing"]
    dates = [t for t, _ in speeds]
    require(
        dates == sorted(set(dates)) == [t for t, _ in dirs] and len(dates) == 4311,
        "Minute coverage",
    )

    def clock(t):
        return (
            datetime.fromtimestamp(t / 1000, timezone.utc)
            .replace(tzinfo=None)
            .isoformat()
        )

    span = [clock(dates[j]) for j in (0, -1)]
    require(
        span
        == [
            previous["series"]["winddata"]["wspeed"][q + "_station_clock"]
            for q in ("first", "last")
        ],
        "Period change",
    )
    result, r = receipt(folder, "chart")
    address = urlparse(r["url"])
    require(
        address.hostname == "retemet.com"
        and address.path == "/api/v3/devices/230/chart-data",
        "Wrong device",
    )
    require(
        parse_qs(address.query)
        == dict(
            startFrom=["2026-12-03 00:00:00"],
            end=["2026-12-09 01:00:00"],
            bucket=["60"],
        ),
        "Time limits",
    )
    require(result == {"result": "OK", "data": []}, "Review new Ferrere observations")
    source = cache / "mazzucca/channels-1043.json"
    m = read(source)
    names = sorted(row["parameter_name"] for row in m["channels"])
    require(
        m["period"] == "01/01/2021 - 16/12/2026"
        and m["step"] == "Orario (GMT)"
        and m["station"] == "1043",
        "OPAS form",
    )
    require(names == ["Benzene", "NO2", "PM10", "PM2.5", "SO2"], "New channel")
    return dict(
        ferrere=dict(
            files=attachments,
            clock=span,
            minute_labels=len(dates),
            simultaneous_hours=0,
            chart_receipt=r,
            chart_rows=len(result["data"]),
        ),
        opas_historical_menu=dict(
            url="https://opas.isprambiente.it/str_dataview_download",
            station="1043",
            window=m["period"],
            step=m["step"],
            parameters=names,
            captured_catalogue=hashlib.sha256(source.read_bytes()).hexdigest(),
        ),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("project", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    output = inventory(args.cache, args.project)
    path = HERE / "data/availability.json"
    if args.write:
        save(path, output)
    require(read(path) == output, "Result changed")
    print(output["ferrere"]["clock"], output["opas_historical_menu"]["parameters"])
