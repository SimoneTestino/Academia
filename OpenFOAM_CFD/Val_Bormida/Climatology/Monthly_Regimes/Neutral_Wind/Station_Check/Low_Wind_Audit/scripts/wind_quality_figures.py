"""Responsive, bilingual handbook plots built from the archived station checks."""
from datetime import date
import json
from math import log10, floor


def chart_ceiling(maximum):
    scale = 10 ** floor(log10(maximum)) if maximum > 0 else 1
    return next(tick * scale for tick in (1, 2, 4, 5, 8, 10) if tick * scale >= maximum)


def decimal(value, lang, precision=1):
    text = f'{value:.{precision}f}'
    return text.replace('.', ',') if lang == 'it' else text


def grid(maximum, right, bottom):
    parts = []
    for tick in (0, maximum / 2, maximum):
        y = bottom - tick / maximum * (bottom - 12)
        parts.append(f'<path class="plot-rule" d="M34 {y:.2f}H{right}"/>'
                     f'<text class="plot-tick" x="29" y="{y + 3:.2f}" text-anchor="end">{tick:g}%</text>')
    return ''.join(parts)


def monthly_panel(name, values, dates, lang):
    start, end = date(2023, 1, 1), date(2026, 1, 1)
    def x(day):
        return 34 + (day - start).days / (end - start).days * 276
    maximum = chart_ceiling(max(v for v in values if v is not None))
    parts = [grid(maximum, 310, 106)]
    marker = x(date(2024, 7, 9))
    parts.append(f'<path class="plot-marker" d="M{marker:.2f} 9V106"/>')
    points = []
    drawing = False
    for day, value in zip(dates, values):
        if value is None:
            drawing = False
            continue
        px, py = x(day), 106 - 94 * value / maximum
        points.append(f'{"L" if drawing else "M"}{px:.2f},{py:.2f}')
        drawing = True
        parts.append(f'<circle cx="{px:.2f}" cy="{py:.2f}" r="2" class="plot-sample"/>')
    parts.append(f'<path class="plot-series" d="{" ".join(points)}"/>')
    for year in (2023, 2024, 2025):
        parts.append(f'<text class="plot-tick" x="{x(date(year, 1, 1)):.2f}" y="122">{year}</text>')
    description = (f'{name}, frequenza mensile del vento debole. Asse verticale da zero a {maximum:g} per cento.'
                   if lang == 'it' else f'{name}, monthly frequency of light winds. Vertical axis from zero to {maximum:g} percent.')
    return (f'<div class="wind-facet"><strong>{name}</strong><svg viewBox="0 0 320 128" role="img" aria-label="{description}">'
            + ''.join(parts) + '</svg></div>')


def distribution(window, lang):
    it = lang == 'it'
    categories = [('before_2021_2023', '2021–23', 'earlier'), ('after_2025_2026', '2025–26', 'later')]
    columns = []
    for index in range(11):
        values = []
        for period, label, style in categories:
            sample = window[period]['ME00338']
            value = 100 * sample['exact_tenths'][index] / sample['hours']
            values.append((label, style, value))
        columns.append(values)
    maximum = chart_ceiling(max(v for col in columns for _, _, v in col))
    parts = [grid(maximum, 317, 98)]
    for i, col in enumerate(columns):
        x = 47 + 25.2 * i
        for k, (label, style, value) in enumerate(col):
            height = 86 * value / maximum
            parts.append(f'<rect class="plot-bar {style}" x="{x - 7 + 7*k:.2f}" y="{98-height:.2f}" width="6" height="{height:.2f}"><title>{label} · {decimal(value, lang, 2)}%</title></rect>')
        parts.append(f'<text class="plot-tick" text-anchor="middle" x="{x:.2f}" y="114">{decimal(i / 10, lang)}</text>')
    label = 'Frequenza di ciascuna velocità a Dego' if it else 'Frequency of each reported speed at Dego'
    key = ''.join(f'<span><i class="{style}"></i>{label}</span>' for _, label, style in categories)
    axis = 'Velocità media oraria (m/s)' if it else 'Hourly mean speed (m/s)'
    return (f'<div class="wind-distribution"><strong>{label}</strong><div class="plot-legend">{key}</div>'
            f'<svg viewBox="0 0 324 122" role="img" aria-label="{label}. {axis}.">{"".join(parts)}</svg><div class="plot-axis">{axis}</div></div>')


def low_winds(data_dir):
    raw = json.loads((data_dir / 'raw-audit.json').read_bytes())
    neighbors = json.loads((data_dir / 'neighbors.json').read_bytes())['hourly']
    months = sorted(m for m in raw['monthly'] if '2023-01' <= m <= '2025-12')
    if len(months) != 36:
        raise ValueError('Expected three calendar years of monthly wind coverage')
    dates = [date.fromisoformat(m + '-15') for m in months]
    sites = [('Dego–Girini','ME00338'), ('Colle di Cadibona','ME00200'), ('Stella–Burdone','ME00334'), ('Monte Settepani','ME00214')]
    result = []
    for lang in ('it','en'):
        hidden = ' hidden' if lang == 'en' else ''
        panels = []
        for name, code in sites:
            values = []
            for month in months:
                expected = raw['monthly'][month]['expected_hours']
                if code == 'ME00338':
                    paired = raw['monthly'][month]['stations'][code]['paired']
                    n, low = paired['hours'], paired['calm_lt_0_5']
                else:
                    record = neighbors[code]['months'][month]
                    n, low = record['paired_hours'], record['neighbor_below_0p5']
                values.append(100 * low / n if n >= .75 * expected else None)
            panels.append(monthly_panel(name, values, dates, lang))
        name = 'Ore con vento medio sotto 0,5 m/s' if lang == 'it' else 'Hours with mean wind below 0.5 m/s'
        marker = '9 luglio 2024' if lang == 'it' else '9 July 2024'
        window = raw['seasonal_windows']['january_to_october']['before_after_on_identical_clock_slots']
        result.append(f'<div class="wind-audit-plots" data-lang="{lang}" lang="{lang}"{hidden}><div class="plot-heading"><strong>{name}</strong>'
                      f'<span class="plot-date-key">{marker}</span></div><div class="wind-facets">{"".join(panels)}</div>'
                      + distribution(window, lang) + '</div>')
    return ''.join(result)


def bergalli_pairs(data_dir):
    report = json.loads((data_dir / 'bergalli-native-fields.json').read_bytes())
    rows = sorted(report['rows'], key=lambda row: row['interval_start_utc'])
    if not rows or any(row['bergalli_end_m_s'] is None for row in rows):
        raise ValueError('Every plotted CFD field needs its accepted end-of-interval observation')
    return station_pairs(rows, ('bergalli_end_m_s', 'native_model_m_s'),
                         ('Vento a Bergalli nei cinque casi del 2024', 'Wind at Bergalli in the five 2024 cases'),
                         ('Misura a fine ora', 'End-of-hour reading'), ('Campo CFD', 'CFD field'))


def december_daily_pairs(data_dir):
    report = json.loads((data_dir / 'december-verification.json').read_bytes())
    rows = []
    for day, cohort in sorted(report['primary_CET_start_by_UTC_date'].items()):
        if not cohort['hours']:
            continue
        model = cohort['methods']['valley_CFD_response']
        rows.append(dict(interval_start_utc=day, sample_end_utc=f"{day} UTC · n = {cohort['hours']}",
                         observed=model['observed_mean_m_s'], predicted=model['model_mean_m_s']))
    return station_pairs(rows, ('observed', 'predicted'),
                         ('Dego, velocità media nelle ore confrontabili', 'Dego, mean speed during matched hours'),
                         ('Osservata', 'Observed'), ('Ricostruita', 'Reconstructed'))


def station_pairs(rows, keys, titles, observation_labels, model_labels):
    maximum = chart_ceiling(max(max(row[key] for key in keys) for row in rows))
    charts = []
    for index, lang in enumerate(('it','en')):
        left, right, bottom = 52, 292, len(rows) * 28 + 9
        title = titles[index]
        observed, modelled = observation_labels[index], model_labels[index]
        axis_label = 'Velocità orizzontale (m/s)' if lang == 'it' else 'Horizontal wind speed (m/s)'
        dates = ('gen feb mar apr mag giu lug ago set ott nov dic' if lang == 'it' else 'Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec').split()
        lines = []
        for i in range(5):
            x = left + i / 4 * (right - left)
            lines.append(f'<path class="plot-rule" d="M{x} 8V{bottom}"/><text x="{x}" y="{bottom+16}" class="plot-tick" text-anchor="middle">{i * maximum / 4:g}</text>')
        for i, row in enumerate(rows):
            day = date.fromisoformat(row['interval_start_utc'][:10])
            label = f'{day.day} {dates[day.month-1]}'
            a, b = (row[key] for key in keys)
            y = 16 + 28 * i
            x1, x2 = (left + value / maximum * (right-left) for value in (a, b))
            lines.append(f'<g><title>{row["sample_end_utc"]} · {observed}: {decimal(a,lang)} m/s · {modelled}: {decimal(b,lang,2)} m/s</title>'
                         f'<text class="plot-tick" x="{left-12}" y="{y+4}" text-anchor="end">{label}</text><path class="plot-pair" d="M{x1:.2f} {y}H{x2:.2f}"/>'
                         f'<circle class="plot-dot" cx="{x1:.2f}" cy="{y}" r="3.8"/><path class="plot-diamond" d="M{x2:.2f} {y-4.8}l4.8 4.8 -4.8 4.8 -4.8 -4.8z"/></g>')
        hidden = ' hidden' if lang == 'en' else ''
        charts.append(f'<div class="wind-station-pairs" data-lang="{lang}" lang="{lang}"{hidden}><strong>{title}</strong>'
                      f'<div class="plot-legend"><span><i class="pair-observed"></i>{observed}</span><span><i class="pair-model"></i>{modelled}</span></div>'
                      f'<svg viewBox="0 0 310 {bottom+24}" role="img" aria-label="{title}. {axis_label}">{"".join(lines)}</svg><div class="plot-axis">{axis_label}</div></div>')
    return ''.join(charts)


def skill_table(bilingual, data_dir):
    report = json.loads((data_dir / 'wind-skill.json').read_bytes())
    if report['target_nmae_ratio'] != .20 or report['calm_below_m_s'] != .5:
        raise ValueError('Update the handbook method to reflect the changed validation protocol')
    sites = [report['cohorts'][name]['CFD'] for name in ('dego_catalogue', 'bergalli_2024_end')]
    content = []
    for key, it, en in [('pairs', 'Casi confrontati', 'Paired cases'),
                        ('observed_mean_m_s', 'Media osservata (m/s)', 'Observed mean (m/s)'),
                        ('mae_m_s', 'Errore assoluto medio (m/s)', 'Mean absolute error (m/s)'),
                        ('bias_m_s', 'Scarto medio con segno (m/s)', 'Mean signed bias (m/s)'),
                        ('nmae_ratio', 'Errore normalizzato', 'Normalised absolute error')]:
        cells = []
        for site in sites:
            value = site[key]
            if key == 'pairs':
                label = str(value)
            else:
                pct = key == 'nmae_ratio'
                value *= 100 if pct else 1
                sign = '+' if key == 'bias_m_s' and value > 0 else ''
                suffix = '%' if pct else ''
                label = bilingual(*(sign + decimal(value, lang, 1 if pct else 2) + suffix for lang in ('it','en')))
            cells.append(f'<td>{label}</td>')
        content.append('<tr><th scope="row">' + bilingual(it,en) + '</th>' + ''.join(cells) + '</tr>')
    cap = bilingual('Prestazioni del campo neutro originale', 'Performance of the original neutral wind field')
    return (f'<table id="wind-quality-results" class="wind-qa-results"><caption>{cap}</caption><thead><tr><th scope="col">'
            + bilingual('Indicatore','Metric') + '</th><th scope="col">Dego</th><th scope="col">Bergalli</th></tr></thead><tbody>'
            + ''.join(content) + '</tbody></table>')


def native_inlet_table(bilingual, source):
    report = json.loads(source.read_bytes())
    rows = sorted(report['rows'], key=lambda row: row['interval_start_utc'])
    headings = []
    for row in rows:
        stamp = row['interval_start_utc']
        day, clock = int(stamp[8:10]), stamp[11:16]
        headings.append('<th scope="col">' + bilingual(f'{day} dic',f'{day} Dec') + f'<br>{clock}</th>')
    metrics = [('observed','Misura a Dego','Dego observation'),
               ('cadibona_raw','Ingresso da Cadibona','Cadibona input'),
               ('cadibona_CFD','CFD da Cadibona','CFD from Cadibona'),
               ('mazzucca_raw','Ingresso da Mazzucca','Mazzucca input'),
               ('mazzucca_CFD','CFD da Mazzucca','CFD from Mazzucca')]
    result = []
    for name, it, en in metrics:
        cells = []
        for row in rows:
            value = row[name]['speed']
            cells.append('<td>' + bilingual(decimal(value,'it',2),decimal(value,'en',2)) + '</td>')
        result.append('<tr><th scope="row">'+bilingual(it,en)+'</th>'+''.join(cells)+'</tr>')
    return ('<table class="wind-qa-results" id="native-december-results"><caption>'
            + bilingual('Velocità del vento (m/s) · dicembre 2026, ore UTC', 'Wind speed (m/s) · December 2026, UTC')
            + '</caption><thead><tr><th scope="col">'+bilingual('Serie','Series')+'</th>'+''.join(headings)
            + '</tr></thead><tbody>'+''.join(result)+'</tbody></table>')


def current_wind_table(bilingual, data_dir):
    report = json.loads((data_dir / 'december-verification.json').read_bytes())
    sample = report['three_station_supported_by_OPAS_hours_ahead_of_utc']['1']
    scores = [sample['methods'][key] for key in ('valley_CFD_response', 'valley_only')]
    rows = []
    for key, it, en, digits, unit in [
        ('pairs', 'Ore abbinate', 'Paired hours', 0, ''),
        ('mae_m_s', 'Errore assoluto medio (m/s)', 'Mean absolute error (m/s)', 2, ''),
        ('bias_m_s', 'Scarto medio con segno (m/s)', 'Mean signed bias (m/s)', 2, ''),
        ('nmae_ratio', 'Errore normalizzato', 'Normalised speed error', 1, '%'),
        ('direction_mae_deg', 'Errore medio di direzione', 'Mean direction error', 1, '°'),
        ('observed_calm', 'Calme osservate', 'Observed calms', 0, ''),
        ('false_alarms', 'False calme segnalate', 'False calm alarms', 0, ''),
    ]:
        cells = []
        for record in scores:
            number = record[key] * (100 if key == 'nmae_ratio' else 1)
            prefix = '+' if key == 'bias_m_s' and number > 0 else ''
            cells.append('<td>' + bilingual(*(prefix + decimal(number,lang,digits) + unit for lang in ('it','en'))) + '</td>')
        rows.append('<tr><th scope="row">' + bilingual(it,en) + '</th>' + ''.join(cells) + '</tr>')
    caption = bilingual('Verifica a Dego–Girini · 5–10 dicembre 2026',
                        'Evaluation at Dego–Girini · 5–10 December 2026')
    columns = [bilingual('Indicatore', 'Metric'), bilingual('Modello','Model'), bilingual('Solo Mazzucca','Mazzucca alone')]
    return ('<table id="wind-quality-results" class="wind-qa-results"><caption>' + caption +
            '</caption><thead><tr>' + ''.join('<th scope="col">'+col+'</th>' for col in columns) +
            '</tr></thead><tbody>' + ''.join(rows) + '</tbody></table>')


def current_native_table(bilingual, data_dir):
    report = json.loads((data_dir / 'december-native-comparison.json').read_bytes())
    rows = []
    for entry in sorted(report['rows'], key=lambda row: row['interval_start_utc']):
        stamp = entry['interval_start_utc']
        day, hour = int(stamp[8:10]), stamp[11:16]
        cells = []
        for name in ('observed','mazzucca_CFD'):
            reading = entry[name]
            cells.append(bilingual(*(decimal(reading['speed'],lang,2) + ' m/s<br>' +
                                     decimal(reading['from_deg'],lang,0) + '°' for lang in ('it','en'))))
        rows.append('<tr><th scope="row">' + bilingual(f'{day} dic',f'{day} Dec') + ' ' + hour + '</th>' +
                    ''.join('<td>' + cell + '</td>' for cell in cells) + '</tr>')
    caption = bilingual('Calcoli OpenFOAM con ingresso a Mazzucca · dicembre 2026',
                        'OpenFOAM runs with the Mazzucca inlet · December 2026')
    columns = [bilingual('Ora UTC','UTC hour'), bilingual('Misura a Dego','Dego reading'), bilingual('OpenFOAM a Dego','OpenFOAM at Dego')]
    return ('<table id="native-december-results" class="wind-qa-results"><caption>' + caption + '</caption><thead><tr>'
            + ''.join('<th scope="col">' + col + '</th>' for col in columns) +
            '</tr></thead><tbody>' + ''.join(rows) + '</tbody></table>')
