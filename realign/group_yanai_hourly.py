#!/usr/bin/env python3
"""Group the Yanai Nvec time course (PRJNA287810, Levin et al. 2016) into hourly bins (user's choice 2026-12-03).

  python3 group_yanai_hourly.py [samples.tsv]      rewrites samples.tsv in place (backup .bak_hourly first)

Time points come from NCBI BioSample (`timepoint`, minutes after fertilization; one single embryo per sample),
saved in sheets/biosample_PRJNA287810_nematostella_2026-12-03.txt. Group = floor(minutes / 60) as "<h>hpf"
(no space, as the other bundles); the -20 min embryo is its own group "egg (-20min)". Rows are ordered by time;
replicate = 1, 2, ... within a group in time order; `time` = the minutes ("<m>min"); `stage` = "embryo".
Run AFTER counting finishes (count_expression.pl writes columns in samples.tsv order), then rerun make_bundle.sh
(it reuses the featureCounts passes) so the matrices follow the new order.
"""
import os
import re
import shutil
import sys

import realign_settings

SETTINGS = realign_settings.load('MOOP_DATA', 'SHEET_CACHE')
BUNDLE = os.path.join(SETTINGS['MOOP_DATA'], 'Nematostella_vectensis', 'GCA_033964005.1', 'NV2',
                      'expression', 'Yanai_mid_developmental_transition')
BIOSAMPLES = os.path.join(SETTINGS['SHEET_CACHE'], 'biosample_PRJNA287810_nematostella_2026-12-03.txt')


def timepoints():
    text = open(BIOSAMPLES).read()
    minutes = {}
    for record in re.split(r'\n(?=\d+: )', text):
        accession = re.search(r'BioSample: (SAMN\d+)', record)
        point = re.search(r'/timepoint="(-?\d+)"', record)
        if accession and point:
            minutes[accession.group(1)] = int(point.group(1))
    return minutes


def group_of(minute):
    return 'egg (-20min)' if minute < 0 else f'{minute // 60}hpf'


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(BUNDLE, 'samples.tsv')
    minutes = timepoints()
    lines = open(path).read().rstrip('\n').split('\n')
    header = lines[0].split('\t')
    col = {name: index for index, name in enumerate(header)}
    rows = [line.split('\t') for line in lines[1:]]
    for row in rows:
        assert row[col['biosample']] in minutes, f"{row[0]}: no BioSample time point"
    rows.sort(key=lambda row: (minutes[row[col['biosample']]], row[0]))
    seen = {}
    for row in rows:
        minute = minutes[row[col['biosample']]]
        group = group_of(minute)
        seen[group] = seen.get(group, 0) + 1
        row[col['group']] = group
        row[col['replicate']] = str(seen[group])
        row[col['time']] = f'{minute}min'
        row[col['stage']] = 'embryo'
    shutil.copy2(path, path + '.bak_hourly')
    with open(path, 'w') as handle:
        handle.write('\t'.join(header) + '\n')
        for row in rows:
            handle.write('\t'.join(row) + '\n')
    sizes = {}
    for group, count in seen.items():
        sizes[count] = sizes.get(count, 0) + 1
    print(f'{len(rows)} samples in {len(seen)} groups; embryos per group: '
          + ', '.join(f'{n} x {size}' for size, n in sorted(sizes.items())))


if __name__ == '__main__':
    main()
