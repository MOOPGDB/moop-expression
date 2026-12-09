# moop-expression

Makes MOOP expression bundles (counts + TPM/CPM per gene, one folder per experiment) from STAR alignments.

## Set up a working folder

Settings and the experiment list live in a working folder, not in this repo.

```bash
mkdir -p /path/to/expression_work && cd /path/to/expression_work
cp /path/to/moop-expression/expression.conf.example expression.conf     # fill in the paths
cp /path/to/moop-expression/experiments.tsv.example experiments.tsv     # one row per experiment
mkdir -p logs
```

## Make a bundle

Run from the working folder.

```bash
MB=/path/to/moop-expression/make_bundle.sh
$MB --draft-only <experiment>   # 1. draft samples.tsv + experiment.json; read review.tsv; edit them
$MB --sbatch <experiment>       # 2. count (Slurm)
$MB <experiment>                # rerun after edits; finished counts are reused
$MB --all                       # every experiment in experiments.tsv
```

Output: `$MOOP_DATA/<organism>/<assembly>/<gene_set>/expression/<experiment>/`.
Pick the experiment name before the first publish; it cannot change afterwards.

## Check a bundle

```bash
perl /path/to/moop-expression/check_expression_bundle.pl <bundle folder>
perl /path/to/moop-expression/check_expression_bundle.pl --gene-set <gene set folder>
```

Exit 1 = errors; fix them before shipping.

## Per-study scripts

`realign/` has the scripts used to realign or re-quantify specific studies. See `realign/README.md`.

## Tests

```bash
perl tests/draft_expression_metadata_test.pl
perl tests/count_expression_test.pl
perl tests/check_expression_bundle_test.pl
```

Methods and details: `METHODS.md`.
