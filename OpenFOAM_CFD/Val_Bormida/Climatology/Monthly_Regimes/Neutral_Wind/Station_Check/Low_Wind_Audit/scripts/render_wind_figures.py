"""Reproduce the two wind figures and two evaluation tables from the public audit."""
import argparse
from base64 import b64encode
from hashlib import sha256
from pathlib import Path

from wind_quality_figures import (bergalli_pairs, current_native_table, current_wind_table,
                                 december_daily_pairs, low_winds, native_inlet_table, skill_table)


ROOT = Path(__file__).resolve().parents[1]


def bilingual(it, en):
    return f'<span data-lang="it" lang="it">{it}</span><span data-lang="en" lang="en" hidden>{en}</span>'


def fragments(data_dir, edition):
    if edition == 'r58':
        return {
            'monthly-calm-frequencies': low_winds(data_dir),
            'dego-hourly-scores': current_wind_table(bilingual, data_dir),
            'dego-daily-pairs': december_daily_pairs(data_dir),
            'native-december-cases': current_native_table(bilingual, data_dir),
        }
    return {
        "monthly-calm-frequencies": low_winds(data_dir),
        "neutral-field-scores": skill_table(bilingual, data_dir),
        "native-december-cases": native_inlet_table(bilingual, data_dir / 'december-native-comparison.json'),
        "bergalli-case-pairs": bergalli_pairs(data_dir),
    }


def render(blocks, language):
    title = {'it': 'Il vento misurato e calcolato in Val Bormida',
             'en': 'Observed and modelled winds in Val Bormida'}[language]
    css = (ROOT / 'assets/wind-quality.css').read_text(encoding='utf-8')
    fonts = ROOT / 'assets/katex-main'
    face = b64encode((fonts / 'KaTeX_Main-Regular.woff2').read_bytes()).decode('ascii')
    licence = (fonts / 'FONT-LICENSE.txt').read_text(encoding='utf-8')
    style = f"/* {licence} */\n@font-face{{font-family:KaTeX_Main;src:url(data:font/woff2;base64,{face}) format('woff2')}}\n{css}"
    body = []
    for name, block in blocks.items():
        if language == 'en':
            # Apply the same visible-language attributes as the interactive reader.
            block = block.replace('lang="it">','lang="it" hidden>').replace('lang="en" hidden>','lang="en">')
        body.append(f'<section id="{name}">{block}</section>')
    return (f'<!doctype html>\n<html lang="{language}"><head><meta charset="utf-8">'
            f'<meta name="viewport" content="width=device-width, initial-scale=1">'
            f'<title>{title}</title><style>{style}</style></head>'
            f'<body><main><h1>{title}</h1>' + ''.join(body) + '</main></body></html>\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, default=ROOT / 'data', help='directory containing the public JSON inputs')
    parser.add_argument('--edition', choices=('r57','r58'), default='r58', help='handbook edition (default r58)')
    parser.add_argument('--lang', choices=('it','en'), default='en')
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--output', type=Path, help='write the self-contained HTML to this file')
    group.add_argument('--check-handbook', type=Path, help='compare each unmodified bilingual figure/table with an HTML edition')
    args = parser.parse_args()
    blocks = fragments(args.data, args.edition)
    if args.check_handbook:
        edition = args.check_handbook.read_text(encoding='utf-8')
        for name, block in blocks.items():
            if edition.count(block) != 1:
                parser.exit(1, f'{name}: exact bilingual component missing or repeated\n')
            print(f'{name}  {sha256(block.encode()).hexdigest()}')
    else:
        args.output.write_text(render(blocks, args.lang), encoding='utf-8')


if __name__ == '__main__':
    main()
