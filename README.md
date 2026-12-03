# Expression bundles (compute side)

Turns STAR alignments into the expression bundles MOOP reads: one folder per experiment with
`samples.tsv`, `experiment.json`, `counts.tsv`, `tpm.tsv`, `qc.tsv` and `provenance.json`. The format is
`notes/EXPRESSION_BUNDLE_SPEC.md`. copy2moop ships the bundles with the gene set.

| File | What it does |
|---|---|
| `make_bundle.sh` | The driver: for each experiment in `experiments.tsv`, drafts the metadata and then counts. `--sbatch` submits the run to Slurm. |
| `draft_expression_metadata.pl` | Writes `samples.tsv` and `experiment.json` (only when they are absent, because you edit them by hand) and `review.tsv` (on every run). |
| `count_expression.pl` | Runs featureCounts and writes `counts.tsv`, `tpm.tsv`, `qc.tsv` and `provenance.json`. |
| `expression.conf.example` | Settings: where the build data, sheets, logs and featureCounts output are. Copy it to your working folder as `expression.conf`. |
| `experiments.tsv.example` | One row per bundle: its organism, gene set, project, alignments, GTF, sheet and options. Copy it to your working folder as `experiments.tsv`. |
| `check_expression_bundle.pl` | Checks a bundle against the rules the site's code applies (notes/EXPRESSION_CHECKER_FROM_WEB_2026-12-02.md). Errors = the site would hide the experiment or break gene pages; exit 1. Run by make_bundle.sh after counting and by copy2moop_v2.sh before sending. `--gene-set <dir>` checks every bundle of a gene set. |
| `tests/` | Tests that run on made-up data: `perl tests/draft_expression_metadata_test.pl`, `perl tests/count_expression_test.pl`, `perl tests/check_expression_bundle_test.pl`. |

**The repository holds only the scripts.** `expression.conf` and `experiments.tsv` live in a working
folder outside it, like `OMA_v2/` and `orthofinder_v2/`. The same folder holds the downloaded sheets
(`sheets/`), the Slurm logs (`logs/`) and the featureCounts output (`featurecounts/`). The build data
folder gets only the finished bundles. **All data paths live in those two files, never in the
scripts**, so when the data moves you edit only those two files.

## Two routes

These scripts are **route A**: reads aligned to a genome with STAR, counted per gene with featureCounts (the
BAMs are also the JBrowse tracks). **Route B** is salmon against a set of transcripts, for gene sets whose
reference is a transcriptome or when only explorer values are wanted (first used for Smed Davies 2017; scripts
in `realign/`). Both make the same bundle files and pass the same checker. When to use which, and exactly how
each was run: `notes/EXPRESSION_METHODS.md`.

## Setup

```bash
mkdir -p /path/to/expression_v2 && cd /path/to/expression_v2
cp <repo>/config/expression/expression.conf.example expression.conf   # set WORK and MOOP_DATA
cp <repo>/config/expression/experiments.tsv.example experiments.tsv   # one row per experiment
```

`make_bundle.sh` reads `--conf <file>`, else `$EXPRESSION_CONF`, else `./expression.conf`, so run it from
the working folder.

## Making a bundle

```bash
cd /path/to/expression_v2; MB=<repo>/config/expression/make_bundle.sh
$MB --draft-only <experiment>   # 1. draft; read review.tsv; edit samples.tsv / experiment.json
$MB --sbatch <experiment>       # 2. count (6 min for 18 samples, 8 CPUs)
$MB <experiment>                # after more edits to samples.tsv: the counts are reused, seconds
$MB --all                       # every experiment in experiments.tsv
```

The bundle goes to `$MOOP_DATA/<organism>/<assembly>/<gene_set>/expression/<experiment>/`.
featureCounts output goes to `$COUNTS_WORK/<organism>/<assembly>/<gene_set>/<experiment>/` in the working folder.

**The experiment name is permanent.** Once a bundle is on the site, its folder name is an identifier
there, so pick it before the first publish.

## How samples are named (draft_expression_metadata.pl)

- **Which samples:** a project's samples are the STAR folders whose `Log.out` `readFilesIn` has
  `/<project>/` in a FASTQ path. ChIP and other non-RNA libraries are dropped and listed in `review.tsv`.
- **Default `names = sheet`:** the track sheet's NAME is used, because the sheet is curated by hand.
  - Each sample's reads are still looked up in the core's `Sample_Report.csv` (in-house runs) or ENA
    (public runs).
  - A sample whose core name differs is listed in `review.tsv` as `core_name_differs`. Example: MOLNG-1180
    samples 31/32/38 are "FemaleMesentery_MM*" in the core report and male in the sheet; the male-specific
    genes confirm male (2026-12-02).
  - **A label shift stops the run:** this is when the core's name for a sample's reads is the sheet's name
    for another sample. It is the MOLNG-1901/2127 pattern of 2026-10-21, where 22 of 24 samples were wrong.
- **`names = core`:** the reads' own names win instead.
- **`NGS_file`:** the sheet's NGS_file column is compared with the aligned FASTQs but never trusted, because
  some of its cells are blank or pasted.
- **Sheet columns used:** stage, tissue, condition, sex, time_point (→ `time`), treatment, biosample,
  bioproject, ACCESS (→ `access_level`) and the track files.
- **Paired-end reads aligned one at a time:** a sample aligned from read-2 files only is listed as
  `read2_only`, and one aligned from read-1 and read-2 files as single-end reads as
  `read1_and_read2_mixed`. Count each library once: keep its R1 sample in `samples.tsv` and drop the R2
  one. The Smith WH_Bell projects were aligned this way (2026-12-02).
- **Groups:** a group comes from the name (`hox1a-sh2-1` → group `hox1a-sh2`, replicate 1). Check it; you
  set groups and display order by editing `samples.tsv`.

## How counting works (count_expression.pl)

- **Annotation:** the gene set's own `genes.gtf` in the build folder (`gtf` = `-` in `experiments.tsv`), so
  the counts use exactly the gene models MOOP loaded. For Nvec NV2 its exons are identical to
  `NV2g.20240221.gtf` (191,152 exon/gene positions, checked 2026-12-02).
- **Command:** `featureCounts -t exon -g gene_id`. Reads that map to several places or overlap several
  genes are not counted, as with htseq-count's defaults.
- **Strand, decided per sample:** every sample is counted unstranded, forward and reverse. The sample is
  stranded when one of forward/reverse assigns ≥3× the other, and unstranded when they are within 1.5×.
  Anything in between stops the run; give `strand` in `experiments.tsv` to settle it. `qc.tsv` shows all
  three shares for every sample.
  - Why: the old htseq counts used the wrong strand for stranded libraries, assigning 3–7% of reads
    instead of 42–57%.
  - One project can mix library types, so each sample gets its own decision.
- **Paired-end BAMs** (STAR given both mates): counted with `-p --countReadPairs`, so a count is a fragment.
  featureCounts' own refusal of the wrong mode tells the layout. A bundle that mixes single- and paired-end
  BAMs stops. `provenance.json` gives `library_layout`.
- **TPM:** count ÷ the gene's exon-union length (featureCounts' `Length` column), scaled to 1,000,000 per
  sample. A gene with no length gets `NA`.
- **CPM** when the bundle's `experiment.json` says `"unit": "CPM"`: count ÷ the sample's total gene count ×
  1,000,000, no length. Use it for 3'-end libraries (3' Tag-Seq, QuantSeq): one read per molecule whatever the
  gene's length, so dividing by length would be wrong. Set the unit in `experiment.json` before counting; any
  unit other than TPM or CPM stops the script. Still written to `tpm.tsv`; `provenance.json` gives `unit`.
- **Experiment title:** the last part of the sheet's CATEGORY plus its `source` lab, e.g. "Alpha-amanitin
  time course (Bazzini Lab)". The sheet comes first and `MASTER_DATA_DESCRIPTION.txt` only fills gaps,
  because some master blocks are stale. MOLNG-1901's block, for example, describes adult tissues.
- **Low assignment:** `qc.tsv` marks `low_assignment` when under 10% of a sample's reads are assigned.
- **`provenance.json`:** the GTF and its md5, the STAR version and genome, the featureCounts version and
  the strand of each sample. A `notes` value you write there survives reruns.
