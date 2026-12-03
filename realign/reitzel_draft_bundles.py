#!/usr/bin/env python3
"""Draft samples.tsv + experiment.json for the three Reitzel Lab (Leach et al.) Nematostella 3' Tag-Seq
projects, realigned 2026-12-03 (realign/realign_reitzel_tagseq.sbatch, job 5670886). 2026-12-03, Claude for smr.

  python3 draft_reitzel_tagseq.py            writes only where samples.tsv / experiment.json are absent

Samples are BioSamples (a sample's runs were concatenated before alignment); the BAMs are in
realign/out/<project>/<BioSample>/<BioSample>.Aligned.sortedByCoord.out.bam, so samples.tsv has a bam column
and count_expression.pl counts from it. Unit CPM (3' Tag-Seq: one read per molecule).

Time points (sources: GEO GSE132202 / GSE132526 / GSE143861 sample records; the papers' methods, PMC6684457 and
PMC7222589). Lights on 07:00 = ZT0, lights off 19:00 = ZT12.
  PRJNA546501 light removal: every 4 h for 3 days, 17 time points (no 18th: too few animals). Light:dark animals
      had the light removed at ZT0 of day 2 (hour 24); dark:dark animals were in constant dark throughout.
      Time point k = hour 2 + 4(k-1) (ZT2 ... ZT66). First point ZT2 = 09:00, confirmed by smr 2026-12-03 from
      the paper's Fig. S1 (PMID 31264275; sampling points in ZT, ZT2 = 9:00 AM).
  PRJNA548291 light colour: every 4 h over 24 h starting at ZT2 (stated): time point k = ZT 2 + 4(k-1).
  PRJNA601911 in situ (Great Sippewissett Marsh, June 2018): hourly 08:00 to 17:00, time point k = (7 + k):00;
      single animals and pooled samples at each hour.
Group names are then rewritten to clock times by reitzel_clock_names.py (Sofia 12-03: "light:dark day 1 09:00",
"red light 09:00"; the ZT goes to a `zt` column). `time` is written in hours (ZT hours for the lab studies, hour of the day for the field study) so the site
reads it; `treatment` names the series (the field study's single animal / pooled is in `sample_type`).
"""
import json
import os
import re

WORK = '/n/sci/SCI-004223-SBGENOMES/dev/smr_dev/expression_v2'
REALIGN = os.path.join(WORK, 'realign')
LIBRARIES = os.path.join(REALIGN, 'reitzel_tagseq_libraries.tsv')
RUN_TABLES = '/n/sci/SCI-003939-SBNVEC/SRA/nvec/Leach_2019/GPL23802'
GENE_SET = ('/n/sci/SCI-004223-SBGENOMES/dev/smr_dev/moop/build_and_load_db/v2/data/'
            'Nematostella_vectensis/GCA_033964005.1/NV2')

COLUMNS = ['sample_id', 'group', 'replicate', 'stage', 'tissue', 'condition', 'time', 'treatment', 'sample_type',
           'biosample', 'run_accession', 'gsm', 'bam']


def run_table(project):
    """BioSample -> {column: value} (first run's row; runs of one BioSample share the sample fields) + run list."""
    rows = {}
    runs = {}
    with open(os.path.join(RUN_TABLES, f'{project}.SraRunTable.txt')) as handle:
        header = handle.readline().rstrip('\n').split('\t')
        for line in handle:
            row = dict(zip(header, line.rstrip('\n').split('\t')))
            rows.setdefault(row['BioSample'], row)
            runs.setdefault(row['BioSample'], []).append(row['Run'])
    return rows, runs


def light_removal(row):
    ## light = "dark cycling timepoint: light:dark, time point 3, replicate D"
    match = re.search(r'(light:dark|dark:dark), time point (\d+), replicate ([A-D])', row['light'])
    condition, point, letter = match.group(1), int(match.group(2)), match.group(3)
    hour = 2 + 4 * (point - 1)
    if condition == 'dark:dark':
        series, group = 'dark:dark', f'dark:dark ZT{hour}'
    elif hour < 24:
        series, group = 'light:dark, light removed at 24h', f'light:dark ZT{hour}'
    else:
        series, group = 'light:dark, light removed at 24h', f'light removed ZT{hour}'
    return group, letter, condition, f'{hour}h', series, (condition != 'light:dark', hour)


COLOURS = ['dark:dark', 'red light:dark', 'green light:dark', 'blue light:dark']


def light_colour(row):
    point = int(re.search(r'(\d+)', row['time_point']).group(1))
    letter = row['replicate'].replace('replicate ', '')
    hour = 2 + 4 * (point - 1)
    colour = row['treatment']
    name = colour.replace(' light:dark', '')
    name = name if colour == 'dark:dark' else name + ' light'
    return f'{name} ZT{hour}', letter, colour, f'{hour}h', colour, (COLOURS.index(colour), hour)


def in_situ(row):
    point = int(row['timepoint'])
    hour = 7 + point
    kind = 'single animal' if row['sample_type'] == 'individual' else 'pooled'
    ## single animal / pooled is a sample type, not a condition or treatment (Sofia 12-03): only in sample_type
    return f'{hour:02d}:00 {kind}', '', '', f'{hour}h', '', (kind != 'single animal', hour), kind


PROJECTS = {
    'PRJNA546501': {
        'experiment': 'Leach_light_removal',
        'label': 'Light removal, 3 days (Reitzel Lab)',
        'summary': ("Single adults sampled every 4 hours for 3 days (17 time points, 4 animals each) after a month in "
                    "12h light:12h dark or in constant dark; the light:dark animals had the light removed after the "
                    "first 24 hours. Sequenced from the 3' end (3' Tag-Seq); values in CPM. Times are clock times in "
                    "the lab (lights on 07:00, off 19:00)."),
        'citation': ('Leach WB, Reitzel AM (2019) Transcriptional remodelling upon light removal in a model cnidarian: '
                     'losses and gains in gene expression. Mol Ecol 28:3413-3426. PMID 31264275'),
        'project_accession': 'PRJNA546501 (GEO GSE132202)',
        'sample': light_removal,
    },
    'PRJNA548291': {
        'experiment': 'Leach_light_colour',
        'label': 'Light colour, 24 hours (Reitzel Lab)',
        'summary': ("Single adults kept a month in red, green or blue 12h light:12h dark, or in constant dark, then "
                    "sampled every 4 hours over 24 hours (6 time points, 4 animals each). Sequenced from the 3' end "
                    "(3' Tag-Seq); values in CPM. Times are clock times in the lab (lights on 07:00, off 19:00)."),
        'citation': ('Leach WB, Reitzel AM (2020) Decoupling behavioral and transcriptional responses to color in an '
                     'eyeless cnidarian. BMC Genomics 21:361. PMID 32410571'),
        'project_accession': 'PRJNA548291 (GEO GSE132526)',
        'sample': light_colour,
    },
    'PRJNA601911': {
        'experiment': 'Leach_in_situ_daily',
        'label': 'Field day, hourly (Reitzel Lab)',
        'summary': ("Adults placed in pens in Great Sippewissett Marsh (Massachusetts) and recaptured every hour from "
                    "08:00 to 17:00 (June 2018), as single animals and as pooled samples. Sequenced from the 3' end "
                    "(3' Tag-Seq); values in CPM."),
        'citation': 'GEO GSE143861: Global temporal gene expression of Nematostella vectensis in-situ (Reitzel Lab).',
        'project_accession': 'PRJNA601911 (GEO GSE143861)',
        'sample': in_situ,
    },
}


def libraries():
    by_project = {}
    with open(LIBRARIES) as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            project, sample = line.rstrip('\n').split('\t')[:2]
            by_project.setdefault(project, []).append(sample)
    return by_project


def main():
    by_project = libraries()
    for project, spec in PROJECTS.items():
        bundle = os.path.join(GENE_SET, 'expression', spec['experiment'])
        os.makedirs(bundle, exist_ok=True)
        table, runs = run_table(project)
        samples = []
        for biosample in by_project[project]:
            bam = os.path.join(REALIGN, 'out', project, biosample, f'{biosample}.Aligned.sortedByCoord.out.bam')
            assert os.path.isfile(bam), bam
            row = table[biosample]
            group, letter, condition, time, series, order, *rest = spec['sample'](row)
            samples.append({
                'sample_id': f'{project}.{biosample}', 'group': group, 'replicate': letter, 'stage': 'adult',
                'tissue': 'whole animal', 'condition': condition, 'time': time, 'treatment': series,
                'sample_type': rest[0] if rest else '', 'biosample': biosample, 'run_accession': ';'.join(runs[biosample]), 'gsm': row['Sample Name'],
                'bam': bam, '_order': order,
            })
        samples.sort(key=lambda s: (s['_order'], s['replicate'], s['biosample']))
        ## replicate = A-D where the lab gave letters; otherwise 1, 2, ... within the group
        seen = {}
        for sample in samples:
            seen[sample['group']] = seen.get(sample['group'], 0) + 1
            if not sample['replicate']:
                sample['replicate'] = str(seen[sample['group']])
        path = os.path.join(bundle, 'samples.tsv')
        if os.path.exists(path):
            print(f'{path} exists, kept')
        else:
            with open(path, 'w') as handle:
                handle.write('\t'.join(COLUMNS) + '\n')
                for sample in samples:
                    handle.write('\t'.join(sample[c] for c in COLUMNS) + '\n')
        path = os.path.join(bundle, 'experiment.json')
        if os.path.exists(path):
            print(f'{path} exists, kept')
        else:
            experiment = {'label': spec['label'], 'summary': spec['summary'], 'lab': 'Reitzel Lab',
                          'citation': spec['citation'], 'project_accession': spec['project_accession'],
                          'assay': 'bulk_rna', 'unit': 'CPM', 'access_level': 'PUBLIC', 'detect_threshold': 1,
                          'contact': ''}
            with open(path, 'w') as handle:
                json.dump(experiment, handle, indent=2, ensure_ascii=False)
                handle.write('\n')
        groups = list(dict.fromkeys(s['group'] for s in samples))
        print(f"{project} -> {spec['experiment']}: {len(samples)} samples, {len(groups)} groups: "
              + ' | '.join(groups[:4]) + ' ... ' + groups[-1])


if __name__ == '__main__':
    main()
