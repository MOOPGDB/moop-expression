# realign/: per-study scripts

Scripts used to realign or re-quantify specific studies.

## Use

1. Add the `realign/` settings to your `expression.conf` (see `expression.conf.example`).
2. Copy the study's library table into `$REALIGN_WORK`. Read paths in it are relative to the read folder named in
   the settings, or absolute.
3. Run from the working folder (Slurm logs go to `logs/` there):

```bash
sbatch /path/to/moop-expression/realign/realign_smith_paired.sbatch
python3 /path/to/moop-expression/realign/reitzel_draft_bundles.py
```

| File | What | Settings used |
|---|---|---|
| `realign_smith_paired.sbatch`, `libraries.tsv` | Nvec Smith lab (WH_Bell_1912_5613/5981): STAR, R1+R2 as pairs | REALIGN_WORK, NVEC_STAR_INDEX, NVEC_RAW (first run: job 5661965) |
| `realign_interleaved_paired.sbatch`, `interleaved_libraries.tsv` | Nvec Technau PRJNA200689: interleaved FASTQ split into mates, STAR as pairs | REALIGN_WORK, NVEC_STAR_INDEX, NVEC_RAW (job 5662587) |
| `davies_2017_download.sh`, `davies_2017_runs.tsv` | Smed Davies 2017 (PRJNA324545): reads from NCBI SRA, read counts checked | DAVIES_READS |
| `salmon_quant.sbatch` | Smed Davies 2017: salmon quant per run | DAVIES_WORK, DAVIES_READS |
| `davies_2017_build_bundle.py` | Smed Davies 2017: salmon output -> bundle (counts, TPM, qc, samples + run_accession) + label check vs GEO | DAVIES_WORK, MOOP_DATA |
| `realign_reitzel_tagseq.sbatch`, `reitzel_tagseq_libraries.tsv` | Nvec Reitzel Lab 3' Tag-Seq (PRJNA546501, PRJNA548291, PRJNA601911; 298 samples): cutadapt trim (leader+GGG, poly-A, adapter), STAR single-end | REALIGN_WORK, NVEC_STAR_INDEX, REITZEL_READS |
| `reitzel_draft_bundles.py`, `reitzel_count.sbatch` | Draft the 3 Reitzel CPM bundles (groups, ZT times, series) and count + check them (copies of `draft_reitzel_tagseq.py` / `count_reitzel_tagseq.sbatch`) | REALIGN_WORK, REITZEL_READS, MOOP_DATA; count: EXPRESSION_REPO, COUNTS_WORK |
| `reitzel_clock_names.py` | Light studies: group names from ZT to lab clock time (ZT2 = 09:00), ZT kept in a `zt` column | none (give the samples.tsv files) |
| `group_yanai_hourly.py` | Nvec Yanai PRJNA287810: BioSample minutes -> hourly groups in samples.tsv | MOOP_DATA, SHEET_CACHE |
| `draft_gibson_named_folders.py`, `count_gibson_named_folders.sbatch` | Nvec Gibson MOLNG-2707 + MOLNG-3006 (named STAR folders): draft samples.tsv/experiment.json from the sheet, then count + check | MOLNG, MOOP_DATA, SHEET_CACHE; count: EXPRESSION_REPO, COUNTS_WORK |
