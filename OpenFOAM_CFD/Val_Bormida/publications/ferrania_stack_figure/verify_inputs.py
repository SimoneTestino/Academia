"""Check every bundled input against its source receipt before rendering."""

import hashlib
import json
from pathlib import Path

here = Path(__file__).resolve().parent
receipt = json.loads((here / "inputs.json").read_text())
for name, expected in receipt["packed_inputs_sha256"].items():
    path = here / "inputs" / name
    actual = hashlib.sha256(path.read_bytes()).hexdigest()
    if actual != expected:
        raise ValueError(f"{name} failed its SHA-256 integrity check")
    print(f"{name} verified")
