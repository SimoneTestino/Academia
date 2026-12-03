"""Check the nominal thermal-bench inputs against BTEX half-hour plant averages.

Reads user-supplied PANGAEA archives. Only the operating-day aggregate is emitted.
Falocchi et al., DOI 10.1594/PANGAEA.898756 (CC BY-NC 4.0).
"""
import argparse
import csv
import hashlib
import io
import json
from datetime import datetime, timedelta
from pathlib import Path
from statistics import mean
from zipfile import ZipFile

DATE = datetime(2017, 2, 14)
HALF_HOUR = timedelta(minutes=30)
MEMBERS = {
    'table': 'datasets/BTEX_incinerator.tab',
    'original': 'OriginalFiles/BTEX_Incinerator.dat',
}


def observations(archive, edition):
    with ZipFile(archive) as source:
        raw = source.read(MEMBERS[edition])
    text = raw.decode('utf-8-sig')
    if edition == 'table':
        text = text.split('*/', 1)[1].lstrip()
    rows = csv.DictReader(io.StringIO(text), delimiter='\t')
    fields = rows.fieldnames
    timestamp, flow, flow_quality, temperature, temperature_quality = fields[3:]
    if 'Nm' not in flow or '°C' not in temperature or 'UTC' not in timestamp:
        raise ValueError(f'Unrecognised column units in {edition}')
    result = {}
    for row in rows:
        if not any((value or "").strip() for value in row.values()):
            continue
        end = datetime.fromisoformat(row[timestamp])
        if end in result:
            raise ValueError(f'Duplicate half-hour ending {end}')
        result[end] = (float(row[flow]), float(row[temperature]),
                       float(row[flow_quality]), float(row[temperature_quality]))
    return result, hashlib.sha256(raw).hexdigest()


def daily_check(series_zip, original_zip):
    table, tab_hash = observations(series_zip, 'table')
    original, orig_hash = observations(original_zip, 'original')
    if table != original:
        raise ValueError('The deposited editions disagree on the half-hour plant observations.')
    # The timestamp closes the averaging interval. The midnight row at the start
    # of 14 February describes the previous day, not the first half-hour of this day.
    intervals = [table[DATE + index * HALF_HOUR] for index in range(1, 49)]
    if not all(qf == qt == 100 for _, _, qf, qt in intervals):
        raise ValueError('Incomplete reliability on the operating day')
    flow = [row[0] for row in intervals]
    temp = [row[1] for row in intervals]
    return {
        'dataset': 'https://doi.org/10.1594/PANGAEA.898756',
        'day_local': DATE.date().isoformat(), 'time_zone': 'UTC+01:00',
        'intervals': len(intervals), 'hours': len(intervals) / 2,
        'matching_timestamps_in_both_editions': len(table),
        'member_sha256': {'table': tab_hash, 'original': orig_hash},
        'flow_Nm3_h': dict(min=min(flow), mean=mean(flow), max=max(flow)),
        'temperature_degC': dict(min=min(temp), mean=mean(temp), max=max(temp)),
        'nominal_minus_measured_mean': {
            'flow_percent_of_measured_mean': 100 * (100000 - mean(flow)) / mean(flow),
            'temperature_degC': 140 - mean(temp),
        },
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('series_zip', type=Path)
    parser.add_argument('original_zip', type=Path)
    args = parser.parse_args()
    print(json.dumps(daily_check(args.series_zip, args.original_zip), indent=2))
