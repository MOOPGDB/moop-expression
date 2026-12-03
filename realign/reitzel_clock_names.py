#!/usr/bin/env python3
"""Reitzel light studies: group names in local clock time instead of Zeitgeber time (Sofia 2026-12-03).
ZT0 = lights on = 07:00 (EST, lab incubator), so ZT h is (7 + h) o'clock; day = calendar day of the experiment
(day 1 starts at midnight before the first sample). `time` stays in ZT hours (line spacing); the ZT goes to a `zt` column.
  python3 reitzel_clock_names.py <samples.tsv> ...      rewrites in place (idempotent: reads ZT from `time`)
"""
import sys


def clock(zt):
    hours = 7 + zt
    return hours // 24 + 1, f'{hours % 24:02d}:00'


def name(series, zt, with_day):
    day, at = clock(zt)
    if series == 'light:dark, light removed at 24h':
        prefix = 'light:dark' if zt < 24 else 'light removed'
    elif series.endswith(' light:dark'):
        prefix = series.replace(':dark', '')
    else:
        prefix = series
    return f'{prefix} day {day} {at}' if with_day else f'{prefix} {at}'


for path in sys.argv[1:]:
    lines = [line.split('\t') for line in open(path).read().rstrip('\n').split('\n')]
    head = lines[0]
    if 'zt' not in head:
        at = head.index('time') + 1
        head.insert(at, 'zt')
        for row in lines[1:]:
            row.insert(at, '')
    col = {key: index for index, key in enumerate(head)}
    with_day = 'removal' in path
    for row in lines[1:]:
        zt = int(row[col['time']].rstrip('h'))
        row[col['zt']] = f'ZT{zt}'
        row[col['group']] = name(row[col['treatment']], zt, with_day)
    open(path, 'w').write('\n'.join('\t'.join(row) for row in lines) + '\n')
    groups = list(dict.fromkeys(row[col['group']] for row in lines[1:]))
    print(path.split('/')[-2], len(groups), 'groups:', ' | '.join(groups[:8]), '...', groups[-1])
