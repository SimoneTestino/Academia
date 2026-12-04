"""Extract two months at Cuneo–Levaldigi from the NOAA NCEI station archive."""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
import io
import json
from pathlib import Path
import tempfile
from urllib.request import urlopen
import zipfile

STATION = "ITM00016113"
PERIODS = ("2024-01", "2026-11")
SOURCE = "https://www.ncei.noaa.gov/pub/data/igra/data/data-por/" + STATION + "-data.txt.zip"


def capture(cache, archive=None):
    """Preserve native lines exactly in each extract and record both SHA-256 values."""
    cache.mkdir(parents=True, exist_ok=True)
    for period in PERIODS:
        path = cache / f"{STATION}-{period}.txt"
        if path.exists() and sha256(path.read_bytes()).hexdigest() != json.loads(path.with_suffix(".json").read_bytes())["sha256"]:
            raise ValueError(f"Cached source has changed: {path.name}")
    if all((cache / f"{STATION}-{period}.txt").is_file() for period in PERIODS):
        return
    if archive:
        raw = archive.read_bytes()
    else:
        with urlopen(SOURCE, timeout=120) as response:
            raw = response.read()
    outputs = {period: bytearray() for period in PERIODS}
    with zipfile.ZipFile(io.BytesIO(raw)) as zipped, zipped.open(f"{STATION}-data.txt") as f:
        period = None
        for line in f:
            if line.startswith(b"#"):
                code, year, month = line.decode("ascii").split()[:3]
                if code != "#" + STATION:
                    raise ValueError("Unexpected IGRA station")
                period = year + "-" + month
            if period in outputs:
                outputs[period].extend(line)
    for period, body in outputs.items():
        dest = cache / f"{STATION}-{period}.txt"
        if not body:
            raise ValueError(f"No corresponding sounding month: {period}")
        if dest.exists() and body != dest.read_bytes():
            raise ValueError(f"Provider revised {period}. Retain the old capture and use a new cache.")
        if not dest.exists():
            receipt = {"source": SOURCE, "station": STATION, "period": period,
                       "archive_sha256": sha256(raw).hexdigest(), "sha256": sha256(body).hexdigest(),
                       "bytes": len(body), "retrieved_utc": datetime.now(timezone.utc).isoformat()}
            dest.with_suffix(".json").write_text(json.dumps(receipt, indent=2) + "\n")
            with tempfile.NamedTemporaryFile(dir=cache, delete=False) as tmp:
                tmp.write(body)
            Path(tmp.name).replace(dest)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("cache", type=Path)
    cli.add_argument("--archive", type=Path, help="Reuse a previously saved full station ZIP")
    args = cli.parse_args()
    capture(args.cache, args.archive)
