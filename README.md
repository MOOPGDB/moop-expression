# moop-expression

Makes MOOP expression bundles (counts + TPM/CPM per gene, one folder per experiment) from STAR alignments.

This is part of MOOP. It makes expression bundles for a MOOP site's gene pages; it is not useful on its own,
without a MOOP site.

## Where this fits in MOOP

<!-- The same table is in every MOOP tool repo; keep them in step. -->
moop-pipeline builds each gene set (`organism.sqlite` and its files) and ships it to the site with copy2moop.

| Repo | Needs moop-pipeline results | moop-pipeline uses its results | Run it |
|---|---|---|---|
| moop-oma | — | ✓ names (human orthologs) and GO terms | before the gene set is built |
| moop-rosettastone | ✓ gene sets, names, organism.sqlite (MOOP mode) | ✓ crosswalk.sqlite, shipped by copy2moop | after all of an organism's gene sets are built |
| moop-orthofinder | ✓ organism.sqlite and protein.aa.fa of the clade's gene sets | ✓ homologs.sqlite per clade, shipped by copy2moop | after the clade's gene sets are built |
| **moop-expression** (this repo) | **✓ the built gene set** | **✓ expression bundles, shipped by copy2moop** | **after the gene set is built** |
| moop-orgdb | ✓ features.tsv and the GO files | — (not shipped) | after the gene set is built |

✓ = yes, — = no. moop-oma also calls moop-pipeline's `find_reference_genome.pl` (`MOOP_PIPELINE` in `oma.conf`).

## Requirements

- A MOOP build data folder with the gene set already built. See [moop-pipeline](https://github.com/MOOPGDB/moop-pipeline).
- The reads already aligned to the genome (BAM files). This does not align reads. `make_bundle.sh` needs STAR's
  output folder; by hand, any BAM works. To align a study first, see `realign/`.

## Make a bundle by hand

The simplest way: BAM files plus two files you write.

1. Make the bundle folder: `$MOOP_DATA/<organism>/<assembly>/<gene_set>/expression/<experiment>/`
2. In it, write `samples.tsv` (tab-separated; `sample_id` and `group` required, `bam` = path to the sample's BAM):

   ```
   sample_id	group	replicate	bam
   wt_1	wild type	1	/path/to/wt_1.bam
   wt_2	wild type	2	/path/to/wt_2.bam
   mut_1	mutant	1	/path/to/mut_1.bam
   ```

3. And `experiment.json` (`label` required; `unit` is `TPM`, or `CPM` for 3'-end libraries):

   ```json
   {"label": "foxA mutant vs wild type (Gibson Lab)", "unit": "TPM", "access_level": "PUBLIC"}
   ```

4. Count and check:

   ```bash
   B=$MOOP_DATA/<organism>/<assembly>/<gene_set>
   perl /path/to/moop-expression/count_expression.pl \
     --bundle $B/expression/<experiment> \
     --gtf $B/genes.gtf \
     --work /path/to/counts_work/<experiment>
   perl /path/to/moop-expression/check_expression_bundle.pl \
     $B/expression/<experiment>
   ```

   Needs featureCounts (subread) on the PATH.

# From a track sheet (make_bundle.sh)

How the bundles are made at SIMR: samples, names and descriptions come from the track sheet.

## Set up a working folder

Settings and the experiment list live in a working folder, not in this repo.

```bash
mkdir -p /path/to/expression_work && cd /path/to/expression_work
cp /path/to/moop-expression/expression.conf.example expression.conf     # fill in the paths
cp /path/to/moop-expression/experiments.tsv.example experiments.tsv     # one row per experiment
mkdir -p logs
```

## expression.conf

Every script finds it the same way (as in every MOOP tool repo, `lib/conf.sh`): `-c FILE` or `--conf FILE`
anywhere on the command line, else `./expression.conf` in the folder you run (or submit) from. The path used is
printed as `config: <path>`. For the `realign/` sbatch scripts, put `-c FILE` after the script name:
`sbatch realign/<script>.sbatch -c FILE`.

Paths and settings, `KEY=value` (bash). Only the first two usually need editing.

| Key | What |
|---|---|
| `WORK` | the working folder |
| `MOOP_DATA` | MOOP's build data folder; bundles are written here |
| `EXPERIMENTS` | the experiment list (default `$WORK/experiments.tsv`) |
| `SHEET_CACHE`, `COUNTS_WORK`, `LOG_DIR` | downloaded sheets, featureCounts output, Slurm logs (defaults under `$WORK`) |
| `FEATURECOUNTS_MODULE`, `THREADS`, `SBATCH_*` | software module and job size |
| `EXPRESSION_REPO`, `REALIGN_WORK`, ... | only for `realign/` scripts |

## experiments.tsv

One row per bundle, tab-separated. `-` = default.

| Column | Example | What |
|---|---|---|
| `experiment` | `Gibson_hox_shRNA_knockdown` | the bundle's name; this is what you give `make_bundle.sh` as `<experiment>` |
| `organism` `assembly` `gene_set` | `Nematostella_vectensis` `GCA_033964005.1` `NV2` | MOOP's names for the gene set |
| `project` | `MOLNG-2127`, `PRJNA189768` | a project name to filter on, when the `alignments` folder holds more than one project (always required). A sample is kept when the path of its reads (as STAR recorded it) contains `/MOLNG-2127/`. Also finds the samples' tracks in the sheet (`MOLNG-2127.<N>`). |
| `alignments` | `/path/to/star_alignments` | STAR output, one folder per sample |
| `gtf` | `-` | `-` = the gene set's own `genes.gtf` |
| `sheet` | Google Sheets URL | the track sheet |
| `master` | `-` | optional extra description file |
| `names` | `sheet` | sample names from the sheet (or `core`) |
| `strand` | `auto` | or `0`/`1`/`2` to force it |

Experiment names: letters, digits, `_ . -`, no spaces. Fixed once published.

## Make a bundle

Run from the working folder. `<experiment>` = a name from the `experiment` column of `experiments.tsv`.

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
