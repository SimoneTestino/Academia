"""Verify decoded coastal map rows and meshes against the eight native scalar fields."""

import argparse
import base64
import hashlib
import json
from pathlib import Path
import numpy as np
from reader_fields import BOUNDS, SHAPE, overlap


def verify(data):
    doc = json.loads((data / "reader.json").read_text())
    assert doc["bounds"] == BOUNDS and len(doc["cases"]) == 8
    for key, case in doc["cases"].items():
        physical = json.loads((data / (key + ".json")).read_text())
        assert case["hash"] == physical["snapshots"][-1]["field_sha256"]
        old_window = case["common"]["regional_share_in_window"]
        assert 0 < old_window <= 1 and all(0 <= x <= 1 for x in case["shares"].values())
        column = np.asarray(physical["columns"]).reshape(SHAPE[:2])
        encoded = np.frombuffer(base64.b64decode(case["column"]), np.uint8).reshape(
            column.shape
        )
        np.testing.assert_array_equal(encoded != 0, column >= 1e-8)
        valid = (column >= 1e-8) & (column <= 1e-3)
        assert (
            np.max(
                abs(
                    np.log10(column[valid])
                    - ((encoded[valid].astype(float) - 1) / 50 - 8)
                )
            )
            <= 0.0100005
        )
        with np.load(data / (key + ".npz")) as f:
            field = f["scalar"]
        assert len(case["receptors"]) == 4
        for site in case["receptors"]:
            i, j = site["cell"]
            assert site["value"] == float(field[j, i, 0])
            nine = field[j - 1 : j + 2, i - 1 : i + 2, 0]
            assert site["low"] == float(nine.min()) and site["high"] == float(
                nine.max()
            )
        for shell in case["shells"]:
            points = np.frombuffer(base64.b64decode(shell["xyz"]), "<u2").reshape(-1, 3)
            faces = np.frombuffer(base64.b64decode(shell["tri"]), "<u2").reshape(-1, 3)
            expected = field.min() < shell["level"] < field.max()
            assert bool(len(faces)) == expected
            if expected:
                assert faces.max() < len(points)
        assert np.isclose(
            sum(case["shares"][p] for p in ("coast", "inland", "sea")), 1, atol=1e-10
        )
    # A homogeneous 1 km field on both supports must produce zero error.
    ones = np.ones(SHAPE[:2])
    src = [445893.0, 4912191.0]
    ref = dict(
        bounds_m=[425000, 4906000, 455000, 4936000],
        columns_info=dict(cell_m=500),
        source_xy_m=src,
        columns=np.ones(3600),
    )
    same = overlap(ones, ref, src)
    assert (
        same["relative_column_l1"] == 0
        and same["regional_share_in_window"] == 900 / 15730
    )
    assert same["regional_share_beyond10_in_window"] == same["local_share_beyond10"]
    return dict(
        cases=len(doc["cases"]),
        sha256=hashlib.sha256((data / "reader.json").read_bytes()).hexdigest(),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    print(json.dumps(verify(p.parse_args().data)))
