# Realignment / re-quantification scripts (as run)

Copies of the scripts and input tables that produced re-processed expression data, kept so the methods can be
reproduced. They are not a general tool: paths are hard-coded to where they ran. The method and the reasons are in
`notes/EXPRESSION_METHODS.md`; each bundle's `provenance.json` records versions and parameters.

| File | What | Ran in |
|---|---|---|
| `realign_smith_paired.sbatch`, `libraries.tsv` | Nvec Smith lab (WH_Bell_1912_5613/5981): STAR, R1+R2 as pairs | `dev/smr_dev/expression_v2/realign/` (job 5661965) |
| `realign_interleaved_paired.sbatch`, `interleaved_libraries.tsv` | Nvec Technau PRJNA200689: interleaved FASTQ split into mates, STAR as pairs | same (job 5662587) |
| `davies_2017_download.sh`, `davies_2017_runs.tsv` | Smed Davies 2017 (PRJNA324545): reads from NCBI SRA, read counts checked | `dev/smr_dev/moop/SRA_downloads/Schmidtea_mediterranea/PRJNA324545_Davies_2017_embryogenesis/` |
| `salmon_quant.sbatch` | Smed Davies 2017: salmon quant per run | `dev/smr_dev/expression_v2/davies_2017/` |
| `davies_2017_build_bundle.py` | Smed Davies 2017: salmon output -> bundle (counts, TPM, qc, samples + run_accession) + label check vs GEO | `dev/smr_dev/expression_v2/davies_2017/` |
| `realign_reitzel_tagseq.sbatch`, `reitzel_tagseq_libraries.tsv` | Nvec Reitzel Lab 3' Tag-Seq (PRJNA546501, PRJNA548291, PRJNA601911; 298 samples): cutadapt trim (leader+GGG, poly-A, adapter), STAR single-end | `dev/smr_dev/expression_v2/realign/` |
| `reitzel_draft_bundles.py`, `reitzel_count.sbatch` | Draft the 3 Reitzel CPM bundles (groups, ZT times, series) and count + check them (copies of `draft_reitzel_tagseq.py` / `count_reitzel_tagseq.sbatch`) | `dev/smr_dev/expression_v2/` |
| `reitzel_clock_names.py` | Light studies: group names from ZT to lab clock time (ZT2 = 09:00), ZT kept in a `zt` column | `dev/smr_dev/expression_v2/` |
| `group_yanai_hourly.py` | Nvec Yanai PRJNA287810: BioSample minutes -> hourly groups in samples.tsv | bundle in the NV2 build folder |
| `draft_gibson_named_folders.py`, `count_gibson_named_folders.sbatch` | Nvec Gibson MOLNG-2707 + MOLNG-3006 (named STAR folders): draft samples.tsv/experiment.json from the sheet, then count + check | same |
