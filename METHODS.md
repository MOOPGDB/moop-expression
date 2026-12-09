# Expression data: methods

How each expression experiment's numbers were made, from raw reads to the bundle on the site. One section per
re-processing. Each bundle's `provenance.json` also records its own tools, versions and parameters (written by
`config/expression/count_expression.pl`); this file is the narrative and the reasons.

Exact scripts used are kept in `config/expression/realign/` (copies of the ones that ran; the working copies
and logs are in `dev/smr_dev/expression_v2/realign/` and `dev/smr_dev/moop/SRA_downloads/`).

## Two routes from reads to a bundle

Which route depends on the reference the gene set sits on. Both end in the same bundle: `counts.tsv` (whole
numbers), `tpm.tsv` (TPM per gene, ids = the gene set's gene ids), `qc.tsv`, `samples.tsv`, `experiment.json`,
`provenance.json`, checked by `config/expression/check_expression_bundle.pl` before shipping.

| | **A. Genome route** (STAR + featureCounts) | **B. Transcriptome route** (salmon) |
|---|---|---|
| Use when | the gene set is on a genome assembly with a GTF of gene models | the "assembly" is a set of transcripts (e.g. Smed smed_20140614), or only explorer values are wanted from new reads |
| Gives | BAMs (also the JBrowse tracks) + gene counts | gene counts + TPM; no BAMs, no tracks |
| Align / map | STAR, spliced, to the genome (options below) | salmon selective alignment to the transcripts (`salmon quant -l A`) |
| Counts | featureCounts on the BAMs: reads/pairs per gene, unique reads only, exons of `genes.gtf`; whole numbers | salmon NumReads per transcript (reads fitting several transcripts are shared, so fractional) → summed per gene → **rounded** |
| TPM | from counts and exon-union gene length (count_expression.pl); **CPM** instead for 3'-end libraries (below) | salmon's TPM (from its effective lengths), summed per gene |
| Strand | decided per sample from featureCounts with -s 0/1/2 (rule below) | salmon infers it (`-l A`); reported in lib_format_counts.json |
| Scripts | `make_bundle.sh` → draft_expression_metadata.pl + count_expression.pl (experiments.tsv) | per study for now: download.sh, salmon_quant.sbatch (config/expression/realign/), then a bundle-building step |
| Used for | Nematostella vectensis NV2 (all 11 experiments) | Schmidtea mediterranea Davies 2017 |

The two kinds of numbers are both TPM but are not identical in detail (featureCounts drops reads that map to
several places; salmon shares them out), so compare experiments made by different routes with care. Each
bundle's provenance.json names its route (`quantifier`: featureCounts or salmon).

# Route A: genome (STAR + featureCounts)

## Counting (all Nematostella bundles, 2026-12-02)

- **Reads to genes:** featureCounts (Subread) 2.0.2, `-t exon -g gene_id`, against the gene set's `genes.gtf`
  (NV2, md5 recorded in provenance). Reads that map to more than one place or overlap more than one gene are
  not counted (featureCounts defaults).
- **Paired-end libraries:** `-p --countReadPairs`, so a fragment (read pair) counts once. Single-end BAMs are
  counted without `-p`; a bundle may not mix the two.
- **Strand:** each BAM is counted three times (`-s 0`, `-s 1`, `-s 2`) and the strand is decided per sample
  from the share of reads assigned: if forward and reverse differ by ≥3x it is stranded that way round; within
  1.5x it is unstranded; in between, counting stops for a person to decide. The decision and all three shares
  are in `qc.tsv`.
- **TPM:** counts / gene length (sum of the gene's merged exon lengths, featureCounts' `Length`), scaled per
  sample to sum to 1,000,000. Written to 3 decimals.
- **CPM (3'-end libraries, 2026-12-03):** when `experiment.json` says `"unit": "CPM"`, count_expression.pl writes
  counts / the sample's total gene count × 1,000,000 (3 decimals), no gene length. A 3' Tag-Seq library gives one
  read per molecule whatever the gene's length, so TPM's length division would rank long genes far too low.
  Spec: EXPRESSION_BUNDLE_SPEC.md, moop website repo, "CPM instead of TPM".
- **Checks before shipping:** `config/expression/check_expression_bundle.pl` (the site's rules: ids are genes
  of the gene set, samples match columns, values, TPM sums; the website's rules).

## Nematostella vectensis: realignment of paired-end libraries (2026-12-02)

**Why:** the first STAR runs (2020-21, `star_alignments/makeRunFiles.sh`, STAR 2.7.3a) treated some paired-end
libraries as single-end:

- **Smith lab, Woods Hole (WH_Bell_1912_5613, WH_Bell_1912_5981; 45 libraries):** read 1 and read 2 of each
  library were aligned as two separate samples, so every fragment was counted twice and each library appeared
  as two samples.
- **Technau lab (PRJNA200689; 7 libraries):** the SRA FASTQs are interleaved (mate 1 and mate 2 of each pair
  one after the other in one file) and were aligned as single-end reads.

**How:**

- STAR 2.7.10b, one run per library with both mates; genome index `/n/sci/SCI-003939-SBNVEC/genomes/Nvec200/`
  (the original index is gone; this one is versionGenome 2.7.4a, which STAR 2.7.3a refuses, so 2.7.10b).
- Options as the first runs (makeRunFiles.sh, stranded branch):
  `--outSAMprimaryFlag OneBestScore --outFilterMultimapNmax 20 --outFilterMismatchNoverLmax 0.1
  --outFilterType BySJout --alignSJoverhangMin 8 --alignSJDBoverhangMin 1 --outFilterMismatchNmax 999
  --alignIntronMin 20 --alignIntronMax 1000000 --alignMatesGapMax 1000000 --outSAMtype BAM SortedByCoordinate
  --outSAMattributes NH HI MD AS nM --outWigType bedGraph --outWigStrand Stranded`; 16 threads; samtools 1.23.1
  index.
- Smith: `--readFilesIn <R1 files> <R2 files> --readFilesCommand zcat` (realign_smith_paired.sbatch,
  libraries.tsv). Job 5661965.
- Technau: each interleaved FASTQ is read as two streams, odd records = mate 1 and even records = mate 2,
  given to STAR as two files; the mate-1 stream checks that both records of every pair carry the same read name
  and the run fails if not (realign_interleaved_paired.sbatch). Pairs aligned = ENA read count for all 7. Job
  5662587.
- Uniquely mapped: Smith WH_Bell_1912_5981 63–74%, WH_Bell_1912_5613 48–66%; Technau 452 76.9%, 453 35.8%,
  454 69.1%, 455 75.4%, 456 60.7%, 457 58.3%, 458 40.8%.
- Bundles point at the new BAMs through a `bam` column in `samples.tsv`; each `provenance.json` has a note.

**Decisions:**

- Smith A/B libraries of a time point are separate libraries from separate spawnings: kept as replicates
  1 and 2.
- Technau 453 (gastrula replicate 2) and 458 (adult female replicate 3) left out of the bundle: they are
  strand-specific (`_ss`) libraries, 14.7% of reads assigned to genes against 34–68% for the others, and less
  like their stage partners than true replicates are (log2(TPM+1) Pearson over 20,867 genes ≥1 TPM: 453 vs 452
  0.853, 458 vs 456/457 0.826/0.847; true replicates 454/455 0.926, 456/457 0.951; 452 vs planula 454 is
  already 0.852). Their tracks stay in JBrowse.
- Gibson developmental: already aligned as pairs; recounted with `-p --countReadPairs`.

## Nematostella vectensis: Reitzel Lab 3' Tag-Seq sets (2026-12-03)

Three projects of the Reitzel Lab (Leach et al.), in the track sheet, never made into bundles:
PRJNA546501 light removal (GSE132202, 136 samples), PRJNA548291 light colour response (GSE132526, 96),
PRJNA601911 in-situ daily time series (GSE143861, 66). Reads (single-end 101 bp, HiSeq 2500; 1, 2 or 4 runs per
sample) in `/n/sci/SCI-003939-SBNVEC/SRA/nvec/Leach_2019/GPL23802/<project>/`. The 2019 STAR runs wrote to
/scratch; only PRJNA601911's BAMs survive.

- **The libraries are 3' Tag-Seq** (found 2026-12-03 from the reads; SRA says only "cDNA"): in 20,000 reads of
  each project, 92-95% start with a 4-base leader + `GGG` (template switch) and 5-19% run into poly-A. So the
  bundles are **CPM**, not TPM (above).
- **Trimmed, then realigned, all three** (the 2019 alignments used untrimmed reads): cutadapt 5.2
  `-n 2 -g '^NNNNGGG' -a AGATCGGAAGAGC --poly-a -q 20 -m 20`, then STAR 2.7.10b single-end with the options
  above, stranded bedGraphs. Test on 200k reads of SAMN13876819: unique 34.0% -> 43.1%, "too short" 26.9% ->
  6.5%; the rest is mostly rRNA ("too many loci" ~25%), which trimming cannot change. Full test sample
  SAMN11960137: 47.5% unique. No UMI de-duplication.
- Script: `config/expression/realign/realign_reitzel_tagseq.sbatch`, one array task per sample of
  `reitzel_tagseq_libraries.tsv` (the sample's runs concatenated); output `expression_v2/realign/out/<project>/<BioSample>/`.
- Realign done (slurm 5670886, 298/298): median unique 45% / 37% / 45%; most of the rest maps to too many loci (rRNA).
- Bundles (`config/expression/realign/reitzel_draft_bundles.py`, counted by `reitzel_count.sbatch`, slurm 5673005):
  all samples forward-stranded; unit CPM; `time` in hours and `treatment` = the series.
  - **Leach_light_removal** (PRJNA546501; Leach & Reitzel 2019, Mol Ecol, PMID 31264275): every 4 h for 3 days, groups
    `light:dark ZT2` .. `ZT22`, `light removed ZT26` .. `ZT66` (light removed at hour 24), `dark:dark ZT2` .. `ZT66`.
    ZT = hours after lights on (07:00); first sample ZT2 = 09:00 (Fig. S1, confirmed by Sofia).
  - Group names in **local clock time** (Sofia 12-03; `reitzel_clock_names.py`): ZT h = (7 + h):00, lab lights on 07:00
    (EST). Light removal: `light:dark day 1 09:00` .. `light:dark day 2 05:00`, `light removed day 2 09:00` ..
    `day 3 13:00`... `dark:dark day 4 01:00` (calendar day of the experiment). Light colour: `red light 09:00` ..
    `red light 05:00` (one 24 h day, ordered by time). `time` stays in ZT hours (line spacing); `zt` column keeps the ZT.
  - **Leach_light_colour** (PRJNA548291; Leach & Reitzel 2020, BMC Genomics, PMID 32410571): `dark:dark`, `red light`,
    `green light`, `blue light` at ZT2 .. ZT22.
  - **Leach_in_situ_daily** (PRJNA601911, GEO GSE143861, no paper found): hourly 08:00-17:00 in the field, single animals
    and pooled samples (`08:00 single animal` .. `17:00 pooled`); `time` = hour of the day. Single animal / pooled is in `sample_type`
    (Sofia 12-03: a sample type, not a treatment); `condition` and `treatment` are empty.
  - Left out, same rule as Yanai (under 0.1M reads assigned to genes): 2 light-removal and 4 colour samples (each
    group keeps 3 of 4); listed in each provenance.json. Rule 23 warnings for samples with low % but >0.1M reads are kept.

## Nematostella vectensis: Yanai Lab mid-developmental transition, PRJNA287810 (2026-12-03)

Levin et al. 2016 (PMID:26886793). Bundle `Yanai_mid_developmental_transition`, made with make_bundle.sh.

- **Nematostella samples only.** The BioProject also holds Amphimedon (124) and Mnemiopsis (40) runs; the 2019
  pipeline aligned those to Nvec200 too (1-2% mapped). make_bundle.sh picks samples by project id in the FASTQ path,
  so its `alignments` is a folder of links to the 123 Nvec samples (`expression_v2/alignments_links/PRJNA287810_nematostella/`, README there).
- **CEL-Seq, a 3'-end method: unit CPM.** 35 bp single-end, forward-stranded. Reads along genes >=2 kb, 5'->3' by tenths:
  34.5% in the 3'-most tenth (Reitzel Tag-Seq 37.6%; a full-length Gibson library 9.4%, even across the gene).
- **Time points** from NCBI BioSample `timepoint` (minutes after fertilization; the track sheet has none):
  single embryos, -20 to 4320 min, 113 time points. Grouped by hour (user): `<h>hpf`; the -20 min embryo is
  `egg (-20min)`. `time` column = minutes. Script: config/expression/realign/group_yanai_hourly.py.
- **5 embryos left out (user):** under 0.1M reads assigned to genes (median embryo 0.86M); their profiles resemble
  their time neighbours far less (best log2(CPM+1) Pearson 0.31-0.64 vs median 0.85; by depth: <0.1M 0.47,
  0.1-0.3M 0.66, 0.3-0.6M 0.82, >0.6M 0.85). The embryos were sequenced; the libraries gave too few reads to
  measure expression. 5hpf and 57hpf therefore have no bar (no data, not zero). Tracks stay in JBrowse.
  Kept: 285, 289, 338 (checker rule 23, low % assigned) -- as alike their neighbours as neighbours are to each other.
- Result: 118 samples, 72 groups, 24,526 genes; checker 0 errors (rule 23 warning for the 3 kept, explained above).

## Nematostella vectensis: Gibson Lab tissue transcriptomes (MOLNG-2707) and foxA mutant (MOLNG-3006) (2026-12-03)

STAR output in named folders (`/n/sci/SCI-003939-SBNVEC/MOLNG/<project>/<sample>/`), which the drafter cannot read
(it wants numbered `<N>/<N>.Log.out`). So samples.tsv + experiment.json are drafted from the track sheet by
config/expression/realign/draft_gibson_named_folders.py (a `bam` column per sample), then counted and checked as
make_bundle.sh does (count_gibson_named_folders.sbatch). Both paired-end, full-length (reads spread evenly along
genes): unit TPM.
- `Gibson_tissue_transcriptomes`: 12 samples, animals S1-S3 x Tentacle / Oral disk / Pharynx / Body wall.
- `Gibson_foxA_mutant`: 18 samples, 48/72/96hpf x wild type / foxA mutant (foxAp4), 3 replicates.
- The sheet marks both PUBLIC; confirm before shipping (unpublished in-house data; the hox set is COLLABORATOR).

# Route B: transcriptome (salmon)

## Schmidtea mediterranea: Davies et al. 2017 embryogenesis (2026-12-02)

**Why:** the bundle holds GEO's RPKM (GSE82280), with no counts, not comparable with TPM, and 773 genes missing
(requested by the website side, 2026-12-02).

**Reads:** PRJNA324545, 40 single-end runs SRR3629913–SRR3629952, one per sample (runs.tsv; GSM and read count
checked against ENA's file report for all 40). Downloaded 2026-12-02 from NCBI's SRA open-data bucket
(`https://sra-pub-run-odp.s3.amazonaws.com/sra/<SRR>/<SRR>`), converted with sratoolkit 3.2.0 `fasterq-dump`,
the number of reads checked against the run's read count, compressed with pigz 2.8 (download.sh). ENA's FASTQ
server was tried first and gave ~20 kB/s that night.
Stored in `dev/smr_dev/moop/SRA_downloads/Schmidtea_mediterranea/PRJNA324545_Davies_2017_embryogenesis/fastq/`.

**Quantification (chosen 2026-12-02: values for the expression explorer only, no JBrowse tracks):**
salmon 2.5.1 (module salmon/2.5.1).

- Reference: the 36,035 smed_20140614 transcripts (`smed_20140614/transcript.nt.fa`, headers cut to the id,
  e.g. `SMED30015584`; same sequences as the assembly's genome.fa). Each gene has exactly one transcript
  (`SMED30015584` -> gene `gene-SMED30015584`). No duplicate sequences, so every transcript is kept.
- Index: `salmon index -t transcripts.fa -i salmon_index_k25 -k 25` (k 25 because the reads are 50/51 bp).
- Quant per run: `salmon quant -i salmon_index_k25 -l A -r <SRR>.fastq.gz -p 8` (selective alignment, salmon's
  default; no bias models; salmon infers the library type). salmon_quant.sbatch.
- Test on Y_1 (SRR3629913): 91.0% of reads mapped, library type U (unstranded); Spearman against every GEO
  RPKM column (35,262 genes in both): own column Y_1 0.963, next Y_3 0.852, lowest SX 0.61.
- Run 2026-12-03 (slurm 5669711, 40/40 OK): 81.9-93.0% of reads mapped. Library type U (unstranded) for the 36
  yolk/embryo/C4 runs; **SR (reverse-stranded) for SX_1-4**.
- Bundle (davies_2017_build_bundle.py, 2026-12-03): `counts.tsv` = salmon NumReads rounded to whole numbers
  (salmon's are fractional: reads that fit several transcripts are shared); `tpm.tsv` = salmon TPM, ids renamed to
  the gene id, 3 decimals, and set to 0 where the rounded count is 0 (< 0.5 reads; removes < 0.05 TPM per sample)
  so count and TPM agree on zero; `tpm_transcripts.tsv` = salmon TPM unaltered; `qc.tsv` = reads, mapping rate,
  library type per sample. Same folder, sample ids and rows as the GEO version, plus a `run_accession` column; unit
  TPM; summary rewritten. All 36,035 genes have values (GEO's table had 35,262). Checker: 0 errors, 0 warnings.
  The GEO version is kept in `dev/smr_dev/expression_v2/davies_2017/original_from_moop_2026-12-02/`.
- Label check (expression_v2/davies_2017/label_check.tsv): every sample's TPM correlates best (Spearman, 35,262
  genes) with its own GEO RPKM column: 0.950-0.969 for yolk, embryos and C4 (next best other column <= 0.93);
  0.890-0.893 for SX_1-4 (next 0.85-0.87). SX is lower because those libraries are stranded: salmon counts them
  strand-aware, GEO's bowtie count was strand-blind.
- Shipped 2026-12-03 09:25 (copy2moop_v2, 7 files).
- Batch note: the 4 sexual-adult runs (SX, 51 bp, HiSeq 2500) were sequenced separately from the others (50 bp,
  HiSeq 2000); differences between SX and the rest are partly that batch.

# Drafting and counting details (moved from the README)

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
