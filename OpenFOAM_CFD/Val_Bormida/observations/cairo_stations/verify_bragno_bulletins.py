"""Reconcile date-specific OPAS records with the Savona daily PM10 indicator."""
import argparse
import hashlib
import json
import re
import subprocess
from pathlib import Path
from urllib.request import urlopen


def pdf_indicator(data, date):
    result = subprocess.run(
        ['pdftotext', '-layout', '-', '-'], input=data, capture_output=True, check=True
    ).stdout.decode()
    if 'nd: valore dell’indicatore non disponibile' not in result:
        raise ValueError('Bulletin legend changed')
    day = '-'.join(reversed(date.split('-')))
    if f'dati del {day}' not in result:
        raise ValueError('Bulletin observation date differs')
    page = result.split('\f')[3]
    rows = page.splitlines()
    index = next(i for i, row in enumerate(rows) if row.strip() == '- Bragno')
    station = rows[index - 1]
    if not station.strip().startswith('Cairo M. SV'):
        raise ValueError('Cannot identify Cairo–Bragno')
    header = next(row for row in rows if 'PM10' in row and 'PM2.5' in row)
    # The PM10 group has two columns: daily mean, then cumulative exceedance count.
    group = header.index('PM10')
    following = header.index('PM2.5')
    cells = [m.group() for m in re.finditer(r'\S+', station)
             if group - (following-group)/2 <= m.start() < following - (following-group)/2]
    if len(cells) != 2 or not cells[1].isdigit():
        raise ValueError(f'Cannot resolve daily mean and exceedance count: {cells}')
    return cells[0]


def verify(evidence, raw, originals, fetch):
    station = next(item for item in evidence['stations'] if item['station'] == 'SV-BRAGNO-MONTENOTTE')
    if raw is not None and hashlib.sha256(raw).hexdigest() != station['sha256']:
        raise ValueError('Historical OPAS snapshot differs from the documented file')
    source = json.loads(raw) if raw is not None else station['selected_raw_rows']
    checks = []
    for record in evidence['daily_bulletins']:
        date = record['date']
        file = originals / (date + '.pdf')
        if fetch:
            with urlopen(record['url'], timeout=25) as response:
                downloaded = response.read()
            if hashlib.sha256(downloaded).hexdigest() != record['sha256']:
                raise ValueError(f'Publisher has revised {date}; review the new file')
            file.write_bytes(downloaded)
        data = file.read_bytes()
        if hashlib.sha256(data).hexdigest() != record['sha256']:
            raise ValueError(f'Different bulletin for {date}')
        key = '-'.join(reversed(date.split('-'))) + ' 00'
        raw_row, = [r for r in source if r['STR_DATA_OSSERVAZIONE'] == key]
        archived, = [r for r in station['selected_raw_rows'] if r['STR_DATA_OSSERVAZIONE'] == key]
        if (raw_row['PM10'], raw_row['VALIDAZIONE']) != (archived['PM10'], archived['VALIDAZIONE']):
            raise ValueError(f'OPAS evidence mismatch for {date}')
        indicator = pdf_indicator(data, date)
        if indicator != record['bragno_pm10']:
            raise ValueError(f'Contradictory bulletin indicator on {date}')
        checks.append(dict(date=date, opas_pm10=raw_row['PM10'], bulletin=indicator,
                           pdf_page=record['page'], bulletin_sha256=record['sha256']))
    return checks


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('evidence_json', type=Path)
    parser.add_argument('--opas-snapshot', type=Path, help='Also verify the complete original 720-row response against its recorded SHA-256.')
    parser.add_argument('bulletin_directory', type=Path)
    parser.add_argument('--fetch-bulletins', action='store_true')
    args = parser.parse_args()
    args.bulletin_directory.mkdir(parents=True, exist_ok=True)
    print(json.dumps(verify(json.loads(args.evidence_json.read_bytes()), args.opas_snapshot.read_bytes() if args.opas_snapshot else None,
                            args.bulletin_directory, args.fetch_bulletins), indent=2))
