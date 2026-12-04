"""Estimate hourly mean wind at Dego–Girini from simultaneous pass wind and UTC time."""
import argparse
import calendar
from datetime import datetime, timezone
import json
import math
from pathlib import Path

import numpy as np


def features(times, speed, bearing):
    """Fixed periodic basis. Time arguments represent the start of UTC hourly intervals."""
    speed = np.asarray(speed, dtype=float)
    bearing = np.asarray(bearing, dtype=float)
    if not len(times) or len(times) != len(speed) or len(speed) != len(bearing):
        raise ValueError("Supply equal, nonempty lists of UTC hours, speeds and bearings")
    if not np.all(np.isfinite(speed) & (speed >= 0)):
        raise ValueError("Pass speed must be finite and nonnegative")
    if any(t.minute or t.second or t.microsecond or (t.utcoffset() and t.utcoffset().total_seconds() != 0) for t in times):
        raise ValueError("Times must be UTC hours on the hour")
    day = 2*np.pi*np.array([t.hour for t in times])/24
    annual_fraction = [(t.timetuple().tm_yday - 1) / (366 if calendar.isleap(t.year) else 365) for t in times]
    year = 2 * np.pi * np.array(annual_fraction)
    daily = np.stack((np.sin(day), np.cos(day), np.sin(2*day), np.cos(2*day)), axis=1)
    annual = np.stack((np.sin(year), np.cos(year)), axis=1)
    interactions = (daily[:,:,None]*annual[:,None,:]).reshape(len(times), -1)
    time_basis = np.column_stack((np.ones(len(times)), daily, annual, interactions))
    available = (speed >= 0.5) & np.isfinite(bearing) & (bearing > 0) & (bearing <= 360)
    rad = np.deg2rad(np.where(available, bearing, 0))
    east, north = -np.sin(rad)*available, -np.cos(rad)*available
    unknown = ((speed >= .5) & ~available).astype(float)
    wind_basis = np.column_stack((np.ones(len(times)), speed, east, north, speed*east, speed*north, unknown))
    return (time_basis[:,:,None]*wind_basis[:,None,:]).reshape(len(times), -1)[:,1:]


def fit_regression(x, target):
    mean = x.mean(axis=0)
    scale = x.std(axis=0)
    scale[scale < 1e-8] = 1.
    z = (x-mean)/scale
    offset = np.mean(target, axis=0)
    penalty = len(target)*.001
    coef = np.linalg.solve(z.T@z + penalty*np.eye(z.shape[1]), z.T@(target-offset))
    return {'mean':mean.tolist(), 'scale':scale.tolist(), 'offset':offset.tolist(), 'coef':coef.tolist()}


def apply_regression(data, x):
    return data['offset'] + ((x-data['mean'])/data['scale'])@np.asarray(data['coef'])


def fit(x, target_speed, target_bearing):
    bearing = np.asarray(target_bearing, dtype=float)
    target_speed = np.asarray(target_speed, dtype=float)
    good = (target_speed >= .5) & (bearing > 0) & (bearing <= 360)
    rad = np.deg2rad(bearing[good])
    components = -target_speed[good,None]*np.column_stack((np.sin(rad),np.cos(rad)))
    return {'schema':1, 'target_station':'ME00338', 'input_station':'ME00200',
            'speed':fit_regression(x,target_speed), 'direction':fit_regression(x[good],components)}


def predict(data, x):
    speed = np.maximum(0., apply_regression(data['speed'], x))
    directions = apply_regression(data['direction'], x)
    lengths = np.linalg.norm(directions, axis=1)
    # A cancelling conditional mean has no preferred bearing.
    out = np.full((len(speed), 2), np.nan)
    valid = lengths > 1e-12
    out[valid] = speed[valid,None]*directions[valid]/lengths[valid,None]
    return speed, out


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('utc', help='UTC hour, e.g. 2026-10-10T12:00Z')
    cli.add_argument('pass_speed', type=float, help='Observed hourly mean at Colle di Cadibona, m/s')
    cli.add_argument('from_degrees', type=float, nargs='?', help='Meteorological wind-from degrees, north is 360 in OMIRL')
    cli.add_argument('--parameters', type=Path, default=Path(__file__).with_name('parameters.json'))
    args = cli.parse_args()
    t = datetime.fromisoformat(args.utc)
    if t.utcoffset() is None:
        cli.error('Specify the UTC offset or Z')
    if args.from_degrees is not None and not 0 < args.from_degrees <= 360:
        cli.error('Use OMIRL directions in (0,360], or omit unknown direction')
    utc = t.astimezone(timezone.utc)
    x = features([utc], [args.pass_speed], [args.from_degrees])
    parameters = json.loads(args.parameters.read_bytes())
    minimum, maximum = parameters['training']['pass_speed_range_m_s']
    speed, uv = predict(parameters, x)
    east, north = uv[0]
    print(json.dumps({'station':'Dego–Girini', 'utc_start':utc.isoformat(timespec='minutes').replace('+00:00','Z'),
                      'pass_speed_within_training_range':minimum <= args.pass_speed <= maximum, 'speed_m_s':float(speed[0]),
                      'from_deg':math.degrees(math.atan2(-east,-north)) % 360 if speed[0] >= .5 and np.isfinite(east) else None},
                     ensure_ascii=False, allow_nan=False))
