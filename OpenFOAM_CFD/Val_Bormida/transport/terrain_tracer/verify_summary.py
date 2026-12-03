"""Recompute the period summary and coverage from the twelve published station aggregates."""
import argparse
import json
import math
from pathlib import Path


def verify(data):
    stations={s['id'] for s in data['stations']}
    sites={s['id'] for s in data['sites']}
    assert stations=={'1043','1044','1187'} and sites=={'ferrania','cengio'}
    assert data['unit']=='s/m3'
    rows=data['periods']
    assert sorted(p['month'] for p in rows)==list(range(13))
    annual=next(p for p in rows if p['month']==0)
    months=[r for r in rows if r['month']>0]
    for r in rows:
        assert 0<r['represented_hours']<=r['classified_hours']<=r['expected_hours']
        assert set(r['values'])==sites
        for series in r['values'].values():
            assert set(series)==stations
            assert all(math.isfinite(x) and x>=0 for x in series.values())
    for k in ('represented_hours','classified_hours','expected_hours'):
        assert sum(r[k] for r in months)==annual[k]
    for site in sites:
        for st in stations:
            reconstructed=math.fsum(r['values'][site][st]*r['represented_hours'] for r in months)/annual['represented_hours']
            assert math.isclose(reconstructed,annual['values'][site][st],rel_tol=1e-12)
    coverage=annual['represented_hours']/annual['expected_hours']
    q=data['verification']
    assert math.isclose(q['selected_calendar_fraction'],coverage)
    assert q['used_for_conditioned_means']==72 and q['simulated_fields']==76
    assert q['relative_max_mass_error']<1e-6 and q['one_grid_check_ratio']>1
    return {'month_count':len(months),'station_count':len(stations),'coverage':coverage,'numerical_cases':q['simulated_fields']}


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('summary',type=Path,nargs='?',default=Path(__file__).with_name('station-summary.json'))
    args=cli.parse_args()
    print(json.dumps(verify(json.loads(args.summary.read_bytes())),indent=2))
