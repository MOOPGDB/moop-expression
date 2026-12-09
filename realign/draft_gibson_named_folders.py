#!/usr/bin/env python3
"""Draft samples.tsv + experiment.json for the Gibson projects whose STAR output is in NAMED folders
($MOLNG/<project>/<sample>/<sample>.Aligned.sortedByCoord.out.bam; MOLNG in expression.conf), which
draft_expression_metadata.pl cannot read (it wants numbered <N>/<N>.Log.out folders). 2026-12-03, Claude for smr.

  python3 draft_gibson_named_folders.py            writes only where samples.tsv / experiment.json are absent

Then count with count_expression.pl (samples.tsv has a bam column) and check, as make_bundle.sh does.
Group names follow the 12-03 decisions: Gibson groups in sentence case, times without a space (48hpf);
gene names keep their case (foxA).
"""
import json
import os
import re

import realign_settings

SETTINGS = realign_settings.load('MOLNG', 'MOOP_DATA', 'SHEET_CACHE')
MOLNG = SETTINGS['MOLNG']
GENE_SET = os.path.join(SETTINGS['MOOP_DATA'], 'Nematostella_vectensis', 'GCA_033964005.1', 'NV2')
SHEET = os.path.join(SETTINGS['SHEET_CACHE'], '1RmSAkjrtZTw6VhpKJBH0HfG5F4VMtPEzXUSOhJLiPBM_1331908411_2026-12-02.tsv')

COLUMNS = ['sample_id', 'group', 'replicate', 'stage', 'tissue', 'condition', 'time', 'treatment',
           'track_keys', 'name', 'name_source', 'bam']


def sheet_rows(project):
    rows = {}
    with open(SHEET) as handle:
        header = handle.readline().rstrip('\n').split('\t')
        for line in handle:
            cells = line.rstrip('\n').split('\t')
            row = dict(zip(header, cells))
            ## the bigwig rows (pos/neg) name the sample; the .bam rows are the alignment tracks of the same samples
            if row.get('molng') == project and re.search(r'\.(pos|neg)\.bw$', row['TRACK_ID']):
                key = re.sub(r'\.(pos|neg)\.bw$', '', row['TRACK_ID'])
                rows.setdefault(key, row)
    return rows


def tissue_sample(folder):
    ## MOLNG-2707_S1-body-wall -> group "Body wall", replicate 1
    match = re.match(r'MOLNG-2707_S(\d)-(.+)$', folder)
    tissue = match.group(2).replace('-', ' ')
    return tissue[0].upper() + tissue[1:], match.group(1), tissue, '', ''


def foxa_sample(folder):
    ## MOLNG-3006_foxAp4_48hpf_1 -> "48hpf foxA mutant", 1;  MOLNG-3006_WT_96hpf_3 -> "48hpf wild type"
    match = re.match(r'MOLNG-3006_(foxAp4|WT)_(\d+hpf)_(\d)$', folder)
    genotype = 'foxA mutant' if match.group(1) == 'foxAp4' else 'wild type'
    return f'{match.group(2)} {genotype}', match.group(3), 'whole animal', genotype, match.group(2)


PROJECTS = {
    'MOLNG-2707': {
        'experiment': 'Gibson_tissue_transcriptomes',
        'label': 'Tissue transcriptomes (Gibson Lab)',
        'summary': 'Adult tissues dissected from three animals (S1-S3): body wall, oral disk, pharynx and tentacles.',
        'sample': tissue_sample,
        'sheet_key': lambda folder: folder,
        'order': ['Tentacle', 'Oral disk', 'Pharynx', 'Body wall'],
    },
    'MOLNG-3006': {
        'experiment': 'Gibson_foxA_mutant',
        'label': 'foxA mutant vs wild type (Gibson Lab)',
        'summary': 'foxA mutant (foxAp4) and wild-type embryos and planulae at 48, 72 and 96 hpf, three replicates each.',
        'sample': foxa_sample,
        'sheet_key': lambda folder: folder.replace('MOLNG-3006_', ''),
        'order': None,
    },
}


def main():
    for project, spec in PROJECTS.items():
        bundle = os.path.join(GENE_SET, 'expression', spec['experiment'])
        os.makedirs(bundle, exist_ok=True)
        sheet = sheet_rows(project)
        samples = []
        for folder in sorted(os.listdir(os.path.join(MOLNG, project))):
            bam = os.path.join(MOLNG, project, folder, f'{folder}.Aligned.sortedByCoord.out.bam')
            if not folder.startswith(project + '_') or not os.path.isfile(bam):
                continue
            group, replicate, tissue, condition, time = spec['sample'](folder)
            key = spec['sheet_key'](folder)
            row = sheet.get(key)
            assert row, f'{folder}: no sheet row {key}'
            sample_id = project + '.' + folder[len(project) + 1:]
            samples.append({
                'sample_id': sample_id, 'group': group, 'replicate': replicate, 'stage': row.get('stage', ''),
                'tissue': tissue, 'condition': condition, 'time': time, 'treatment': row.get('treatment', ''),
                'track_keys': f'{key}.pos.bw;{key}.neg.bw', 'name': row.get('NAME', '').rsplit(' ', 1)[0],
                'name_source': 'sheet', 'bam': bam,
            })
        assert len(sheet) == len(samples), f'{project}: {len(sheet)} sheet tracks vs {len(samples)} BAMs'
        if spec['order']:
            samples.sort(key=lambda s: (spec['order'].index(s['group']), s['replicate']))
        else:
            samples.sort(key=lambda s: (int(s['time'][:-3]), s['condition'] != 'wild type', s['replicate']))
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
            experiment = {'label': spec['label'], 'summary': spec['summary'], 'lab': 'Gibson Lab', 'citation': '',
                          'project_accession': '', 'assay': 'bulk_rna', 'unit': 'TPM', 'access_level': 'PUBLIC',
                          'detect_threshold': 1, 'contact': ''}
            with open(path, 'w') as handle:
                json.dump(experiment, handle, indent=2, ensure_ascii=False)
                handle.write('\n')
        print(f"{project} -> {spec['experiment']}: {len(samples)} samples, groups: "
              + ' | '.join(dict.fromkeys(s['group'] for s in samples)))


if __name__ == '__main__':
    main()
