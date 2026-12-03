"""Read the provider's BTEX tabular edition and preserve its digest."""

import csv
import hashlib
import io

DAY = "2017-02-14T"
LIMIT = 30.0


def load_table(archive, dataset):
    data = archive.read("datasets/" + dataset + ".tab")
    text = data.decode("utf-8-sig").split("*/", 1)[1].strip()
    return list(csv.DictReader(io.StringIO(text), delimiter="\t")), hashlib.sha256(
        data
    ).hexdigest()
