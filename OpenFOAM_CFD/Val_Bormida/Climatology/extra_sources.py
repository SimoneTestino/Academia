"""Preserve station descriptions, use terms, UTC guidance and the independent November holdout."""

import json
from pathlib import Path
from urllib.request import urlopen

from acquire import CACHE, CTX, STATIONS, extract

CACHE.mkdir(parents=True, exist_ok=True)
sources = {
    "public-access.html": "https://www.arpal.liguria.it/tematiche/meteo/servizi-agli-utenti.html",
    "hourly-utc.html": "https://www.regione.liguria.it/pec/26-servizi-online/14279-banca-dati-meteoclimatica.html",
    "data-quality.pdf": "https://www.arpal.liguria.it/files/meteo/PROMEMORIA_AMBIENTEINLIGURIA_ok.pdf",
}
for code, name in STATIONS.items():
    sources[code + "-station.html"] = (
        "https://ambientepub.regione.liguria.it/SiraQualMeteo/script_annali/StazioneCMIRL.asp?stazione="
        + code
    )
    key = CACHE / (code + "_2026_11")
    data, meta = extract(code, name, 2026, "01/11", "30/11")
    key.with_suffix(".csv").write_bytes(data)
    key.with_suffix(".json").write_text(json.dumps(meta, indent=2) + "\n")
    print(code, len(data), flush=True)
import hashlib

receipts = []
for fn, u in sources.items():
    p = CACHE / fn
    if not p.exists():
        p.write_bytes(urlopen(u, timeout=60, context=CTX).read())
    receipts.append(
        {"file": fn, "source": u, "sha256": hashlib.sha256(p.read_bytes()).hexdigest()}
    )
(CACHE / "metadata-sources.json").write_text(json.dumps(receipts, indent=2) + "\n")

sources_manifest = Path(__file__).resolve().parents[1] / "Geography/sources.json"
basin_url = json.loads(sources_manifest.read_bytes())["files"]["basin.geojson"]["url"]
p = CACHE / "basin.geojson"
if not p.exists():
    with urlopen(basin_url, timeout=60, context=CTX) as r:
        content = r.read()
    assert json.loads(content)["features"]
    p.write_bytes(content)
