"""Audit the local clock and use only the two most recent past observations."""

import hashlib
import sys
from datetime import datetime, timedelta
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parents[1]
PARENT = HERE.parent
POST = next(
    d for d in (PARENT / "Post_Projection", PARENT / "post_projection") if d.is_dir()
)
sys.path[:0] = [str(POST / "scripts"), str(PARENT / "scripts")]
from panel import read, require, save

H = timedelta(hours=1)
OLDER = "9a6a0a9c666c5169576ea711d0f4e48f681c258106b4147be410c97f1f715ca4"
CURRENT = "632a306eff48215669d7f204872449b6781cacffe411432b59f47c91325d81bb"
OUT = HERE / "data"


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def acquire(source):
    require(
        sha(source) == CURRENT,
        "Retrieve the dated 17 December capture or use the extracted wind pair archive",
    )
    rows = read(source)
    result = []
    for i, r in enumerate(rows):
        require(
            r["VALIDAZIONE"] == "OPERATORE_PRIMO_LIVELLO"
            and r["NOME_STAZIONE"] == "SV-MAZZUCCA-MONTENOTTE",
            "Invalid flag or station",
        )
        d = datetime.strptime(r["STR_DATA_OSSERVAZIONE"], "%d-%m-%Y %H")
        require(d == datetime(2026, 11, 16) + i * H, "Unexpected label")
        z = [
            None if r[k] is None else float(r[k]) for k in ("VEL. VENTO", "DIR. VENTO")
        ]
        result.append(z)
    return result


def get(a):
    opas = a.project / "Observations/Cairo_Stations/Wind_Pairing/data/pairs.json"
    r = read(opas)
    ref = r["source"]["1043"]["second"]
    require(
        ref["sha256"] == OLDER
        and r["columns"][:2] == ["speed", "from_deg"]
        and len(r["values"]) == 1056,
        "Wrong channel",
    )
    labels = {
        datetime.fromisoformat(r["first"]) + i * H: v[:2]
        for i, v in enumerate(r["values"])
    }
    extra = OUT / "new-hours.json"
    if a.snapshot:
        current = acquire(a.snapshot)
        require(len(current) == 720, "Window")
        for i, v in enumerate(current[:672]):
            require(
                labels[datetime(2026, 11, 16) + i * H] == v, "Prior reading revised"
            )
        addition = dict(
            station="1043",
            url=ref["feed"],
            provider="ARPAL via ISPRA OPAS",
            licence="IODL 2.0",
            capture_sha256=CURRENT,
            older_sha256=OLDER,
            overlap=672,
            prior_blank=24,
            flag="OPERATORE_PRIMO_LIVELLO",
            first_label="2026-12-14T00",
            columns=["speed_m_s", "from_deg"],
            values=current[672:],
        )
        if a.write:
            save(extra, addition)
        require(addition == read(extra), "Different dates")
    add = read(extra)
    require(
        add["capture_sha256"] == CURRENT
        and len(add["values"]) == 48
        and add["older_sha256"] == OLDER,
        "Source receipt",
    )
    for i, v in enumerate(add["values"]):
        t = datetime.fromisoformat(add["first_label"]) + i * H
        require(
            labels.get(t) == ([None, None] if i < 24 else None),
            "Existing observation replaced",
        )
        labels[t] = v
    for s, d in labels.values():
        require(
            0 <= s < 100 and (0 < d <= 360 or s < 0.5),
            "Missing bearing at resolved speed",
        )
    return {t - H: np.array(v, float) for t, v in labels.items()}


def past(history, t):
    # Avoid accidentally passing the current target to the analysis step.
    return np.array([history[t - H], history[t - 2 * H]])


def targets(x, prior):
    speed = x[:, 0]
    bearing = x[:, 1]
    require(
        x.shape == (2, 2) and (speed >= 0).all(), "Expected two previous measurements"
    )
    w = np.zeros(2, dtype=complex)
    valid = speed >= 0.5
    require(np.isfinite(bearing[valid]).all(), "Previous direction")
    w[valid] = -1j * speed[valid] * np.exp(-1j * np.deg2rad(bearing[valid]))
    align = (
        w[0]
        if valid[0]
        else (0j if abs(prior) < 1.0e-12 else speed[0] * prior / abs(prior))
    )
    return dict(lag=w[0], older=w[1], aligned=align)
