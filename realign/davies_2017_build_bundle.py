#!/usr/bin/env python3
"""Build the Davies_2017_embryogenesis expression bundle from salmon quant output (2026-12-03, Claude for smr).

  python3 build_bundle.py            -> bundle/Davies_2017_embryogenesis/ + label_check.tsv

Inputs (all in expression_v2/davies_2017 unless said):
  quant/<sample_id>/quant.sf, lib_format_counts.json, aux_info/meta_info.json, run_accession   (salmon_quant.sbatch)
  original_from_moop_2026-12-02/   the live bundle (GEO RPKM): samples.tsv rows/order, label, citation; RPKM for the label check
  moop-pipeline/notes/DAVIES_2017_SRA_RUNS_2026-12-02.tsv   sample_id -> SRR
  gene set features.tsv            the 36,035 gene ids

Gene = its one transcript (SMED30015584 -> gene-SMED30015584).
counts.tsv = salmon NumReads rounded to whole numbers. tpm.tsv = salmon TPM (3 decimals), set to 0 where the rounded count is 0
(< 0.5 estimated reads), so count and TPM agree on zero; the TPM removed that way is reported (qc.tsv, provenance.json).
"""
import json
import math
import os
import sys

WORK = '/n/sci/SCI-004223-SBGENOMES/dev/smr_dev/expression_v2/davies_2017'
PIPE = '/n/sci/SCI-004223-SBGENOMES/dev/smr_dev/moop/moop-pipeline'
GENE_SET = ('/n/sci/SCI-004223-SBGENOMES/dev/smr_dev/moop/build_and_load_db/v2/data/'
            'Schmidtea_mediterranea/smed_20140614/smed_20140614')
ORIG = os.path.join(WORK, 'original_from_moop_2026-12-02')
RUNS = os.path.join(PIPE, 'notes', 'DAVIES_2017_SRA_RUNS_2026-12-02.tsv')
OUT = os.path.join(WORK, 'bundle', 'Davies_2017_embryogenesis')


def read_tsv(path):
    with open(path) as handle:
        header = handle.readline().rstrip('\n').split('\t')
        rows = [line.rstrip('\n').split('\t') for line in handle if line.strip()]
    return header, rows


def ranks(values):
    order = sorted(range(len(values)), key=lambda index: values[index])
    result = [0.0] * len(values)
    position = 0
    while position < len(order):
        end = position
        while end + 1 < len(order) and values[order[end + 1]] == values[order[position]]:
            end += 1
        average = (position + end) / 2.0 + 1
        for k in range(position, end + 1):
            result[order[k]] = average
        position = end + 1
    return result


def pearson(xs, ys):
    n = len(xs)
    mean_x = sum(xs) / n
    mean_y = sum(ys) / n
    sxy = sxx = syy = 0.0
    for x, y in zip(xs, ys):
        dx = x - mean_x
        dy = y - mean_y
        sxy += dx * dy
        sxx += dx * dx
        syy += dy * dy
    return sxy / math.sqrt(sxx * syy)


def main():
    ## gene ids of the gene set: root features of features.tsv
    feat_header, feat_rows = read_tsv(os.path.join(GENE_SET, 'features.tsv'))
    print('features.tsv header:', feat_header, file=sys.stderr)
    id_col = feat_header.index('uniquename') if 'uniquename' in feat_header else 0
    parent_col = None
    for name in ('parent', 'parent_uniquename', 'parent_id'):
        if name in feat_header:
            parent_col = feat_header.index(name)
    genes = set()
    for row in feat_rows:
        if parent_col is None or row[parent_col] in ('', 'NA', '\\N'):
            genes.add(row[id_col])
    genes = {gene for gene in genes if gene.startswith('gene-')}
    print('genes in gene set:', len(genes), file=sys.stderr)

    ## samples: original order, add run_accession
    sample_header, sample_rows = read_tsv(os.path.join(ORIG, 'samples.tsv'))
    samples = [row[0] for row in sample_rows]
    run_header, run_rows = read_tsv(RUNS)
    srr_of = {row[run_header.index('sample_id')]: row[run_header.index('srr')] for row in run_rows}
    read_length = {row[run_header.index('sample_id')]: row[run_header.index('read_length')] for row in run_rows}
    assert set(srr_of) == set(samples), 'SRA run table and samples.tsv disagree'

    counts = {}
    tpm = {}
    tx_tpm = {}
    qc = []
    strand = {}
    for sample in samples:
        qdir = os.path.join(WORK, 'quant', sample)
        with open(os.path.join(qdir, 'run_accession')) as handle:
            srr = handle.read().strip()
        assert srr == srr_of[sample], f'{sample}: quant run {srr} != table {srr_of[sample]}'
        with open(os.path.join(qdir, 'aux_info', 'meta_info.json')) as handle:
            meta = json.load(handle)
        with open(os.path.join(qdir, 'lib_format_counts.json')) as handle:
            lib = json.load(handle)
        header, rows = read_tsv(os.path.join(qdir, 'quant.sf'))
        name_col, tpm_col, reads_col = header.index('Name'), header.index('TPM'), header.index('NumReads')
        assert len(rows) == 36035, f'{sample}: {len(rows)} transcripts'
        removed = 0.0
        assigned = 0
        for row in rows:
            gene = 'gene-' + row[name_col]
            value = float(row[tpm_col])
            count = int(math.floor(float(row[reads_col]) + 0.5))
            tx_tpm.setdefault(row[name_col], {})[sample] = value
            if count == 0 and value > 0:
                removed += value
                value = 0.0
            counts.setdefault(gene, {})[sample] = count
            tpm.setdefault(gene, {})[sample] = value
            assigned += count
        lib_type = lib.get('expected_format', '')
        strand[sample] = {'U': 'unstranded', 'SR': 'reverse', 'SF': 'forward'}.get(lib_type, lib_type)
        qc.append([sample, srr, read_length[sample], strand[sample], lib_type, str(assigned), str(meta['num_processed']),
                   '%.1f' % meta['percent_mapped'], '%.1f' % meta['percent_mapped'],
                   '%.4f' % lib.get('compatible_fragment_ratio', float('nan')),
                   '%.1f' % removed])

    missing = genes - set(counts)
    extra = set(counts) - genes
    print('genes not quantified:', len(missing), ' quantified ids not genes:', len(extra), file=sys.stderr)
    assert not extra, sorted(extra)[:5]

    os.makedirs(OUT, exist_ok=True)
    gene_ids = sorted(counts, key=lambda g: g.encode())
    with open(os.path.join(OUT, 'counts.tsv'), 'w') as out_counts, open(os.path.join(OUT, 'tpm.tsv'), 'w') as out_tpm:
        out_counts.write('gene_id\t' + '\t'.join(samples) + '\n')
        out_tpm.write('gene_id\t' + '\t'.join(samples) + '\n')
        for gene in gene_ids:
            out_counts.write(gene + '\t' + '\t'.join(str(counts[gene][s]) for s in samples) + '\n')
            out_tpm.write(gene + '\t' + '\t'.join(('%.3f' % tpm[gene][s]).rstrip('0').rstrip('.') or '0'
                                                  for s in samples) + '\n')
    with open(os.path.join(OUT, 'tpm_transcripts.tsv'), 'w') as handle:
        handle.write('transcript_id\t' + '\t'.join(samples) + '\n')
        for tx in sorted(tx_tpm, key=lambda t: t.encode()):
            handle.write(tx + '\t' + '\t'.join(('%.3f' % tx_tpm[tx][s]).rstrip('0').rstrip('.') or '0'
                                               for s in samples) + '\n')
    with open(os.path.join(OUT, 'qc.tsv'), 'w') as handle:
        handle.write('\t'.join(['sample_id', 'run_accession', 'read_length', 'strandedness', 'salmon_library_type',
                                'assigned_to_genes', 'total_reads', 'pct_assigned', 'salmon_percent_mapped',
                                'compatible_fragment_ratio', 'tpm_zeroed_below_half_read']) + '\n')
        for row in qc:
            handle.write('\t'.join(row) + '\n')

    ## samples.tsv: same rows and order, + run_accession
    with open(os.path.join(OUT, 'samples.tsv'), 'w') as handle:
        handle.write('\t'.join(sample_header + ['run_accession']) + '\n')
        for row in sample_rows:
            handle.write('\t'.join(row + [srr_of[row[0]]]) + '\n')

    ## label check: Spearman of new TPM vs every GEO RPKM column, genes in both
    geo_header, geo_rows = read_tsv(os.path.join(ORIG, 'tpm.tsv'))
    geo = {row[0]: row[1:] for row in geo_rows}
    shared = sorted(set(geo) & set(tpm))
    geo_rank = {}
    new_rank = {}
    for index, sample in enumerate(geo_header[1:]):
        geo_rank[sample] = ranks([float(geo[g][index]) for g in shared])
    for sample in samples:
        new_rank[sample] = ranks([tx_tpm[g[5:]][sample] for g in shared])
    label_rows = []
    for sample in samples:
        rhos = {other: pearson(new_rank[sample], geo_rank[other]) for other in geo_header[1:]}
        best = max(rhos, key=rhos.get)
        others = sorted(((rho, other) for other, rho in rhos.items() if other != sample), reverse=True)
        label_rows.append([sample, '%.4f' % rhos[sample], best, '%.4f' % rhos[best], others[0][1], '%.4f' % others[0][0],
                           'OK' if best == sample and rhos[sample] > 0.9 else 'CHECK'])
    with open(os.path.join(WORK, 'label_check.tsv'), 'w') as handle:
        handle.write('sample_id\tspearman_own_geo_column\tbest_geo_column\tbest_rho\tbest_other_column\tbest_other_rho\tverdict\n')
        for row in label_rows:
            handle.write('\t'.join(row) + '\n')
    print('genes in both for label check:', len(shared), file=sys.stderr)
    json.dump({'strand': strand, 'genes_missing': len(missing), 'shared': len(shared)},
              open(os.path.join(WORK, 'build_bundle.summary.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
