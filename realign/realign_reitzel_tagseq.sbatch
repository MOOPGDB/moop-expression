#!/usr/bin/bash
## Realign the three Reitzel Lab (Leach et al.) Nematostella 3' Tag-Seq projects, trimmed this time.
##   PRJNA546501  light removal (GSE132202)            136 samples
##   PRJNA548291  light colour response (GSE132526)     96 samples
##   PRJNA601911  in-situ daily time series (GSE143861) 66 samples
## Reads: $REITZEL_READS/<project>/<SRR>.fastq (single-end 101 bp).
## The 2019 alignments (Leach_2019/.../ALIGNMENTS, scratch) used untrimmed reads; only PRJNA601911's BAMs survive.
##
## Why trim: the libraries are 3' Tag-Seq. 95% of reads start with a 4-base leader + GGG (template switch) and
## ~20% run into the poly-A tail. Untrimmed, STAR drops 27% of reads as "too short"; trimmed, 6.5%
## (test 2026-12-03 on 200k reads of SAMN13876819: unique 34.0% -> 43.1%; the rest is mostly rRNA, "too many loci").
## Trimming (cutadapt 5.2): -n 2 -g '^NNNNGGG' -a AGATCGGAAGAGC --poly-a -q 20 -m 20. No UMI de-duplication.
##
## One array task per sample (line of reitzel_tagseq_libraries.tsv; a sample's runs are concatenated):
##   sbatch realign_reitzel_tagseq.sbatch
## Rerun the same command after a failure: finished samples (Log.final.out + BAM) are skipped.
##
## STAR options as realign_smith_paired.sbatch (makeRunFiles.sh options), single-end, STAR 2.7.10b (the Nvec200 index
## is versionGenome 2.7.4a), stranded bedGraphs (Tag-Seq reads are sense-strand).
## Output: out/<project>/<sample>/<sample>.Aligned.sortedByCoord.out.bam (+ .bai, Log.*, SJ, cutadapt.log).
#SBATCH --job-name=Claude_smr_reitzel_tagseq
#SBATCH --array=1-298%10
#SBATCH --cpus-per-task=8
#SBATCH --mem=40G
#SBATCH --time=4:00:00
#SBATCH --output=logs/realign_reitzel_%A_%a.log
## Submit from the working folder (expression.conf, logs/ there).
set -euo pipefail

## Settings: -c FILE / --conf FILE after the script name (sbatch <script> -c FILE), else expression.conf in the
## folder you submit from. The same rules as lib/conf.sh, written out: sbatch runs a copy of this script.
EXPRESSION_CONF=; REST=()
while [ $# -gt 0 ]; do
  case $1 in
    -c|--conf) [ $# -ge 2 ] || { echo "ERROR: $1 needs a file name" >&2; exit 1; }; EXPRESSION_CONF=$2; shift 2 ;;
    --conf=*)  EXPRESSION_CONF=${1#--conf=}; shift ;;
    *)         REST+=("$1"); shift ;;
  esac
done
set -- ${REST[@]+"${REST[@]}"}
EXPRESSION_CONF=${EXPRESSION_CONF:-${SLURM_SUBMIT_DIR:-$PWD}/expression.conf}
[ -r "$EXPRESSION_CONF" ] || { echo "ERROR: no settings file $EXPRESSION_CONF (give -c FILE, or submit from the working folder)" >&2; exit 1; }
echo "config: $EXPRESSION_CONF" >&2
source "$EXPRESSION_CONF"
: "${REALIGN_WORK:?set REALIGN_WORK in $EXPRESSION_CONF}"
: "${NVEC_STAR_INDEX:?set NVEC_STAR_INDEX in $EXPRESSION_CONF}"
: "${REITZEL_READS:?set REITZEL_READS in $EXPRESSION_CONF}"
## Table paths are relative to a read folder from the settings (the repo's tables) or absolute (older copies)
under() {
  local root=$1 list=$2 part out=()
  IFS=',' read -r -a parts <<<"$list"
  for part in "${parts[@]}"; do [[ $part == /* ]] || part=$root/$part; out+=("$part"); done
  (IFS=','; echo "${out[*]}")
}
WORK=$REALIGN_WORK
GENOME_DIR=$NVEC_STAR_INDEX
LIBRARIES=$WORK/reitzel_tagseq_libraries.tsv
THREADS=${SLURM_CPUS_PER_TASK:-8}

line=$(grep -v '^#' "$LIBRARIES" | sed -n "${SLURM_ARRAY_TASK_ID}p")
[ -n "$line" ] || { echo "no sample line ${SLURM_ARRAY_TASK_ID} in $LIBRARIES" >&2; exit 1; }
IFS=$'\t' read -r project sample fastqs n_runs description <<<"$line"
fastqs=$(under "$REITZEL_READS" "$fastqs")

out=$WORK/out/$project/$sample
if [ -s "$out/$sample.Log.final.out" ] && [ -s "$out/$sample.Aligned.sortedByCoord.out.bam" ]; then
  echo "$project $sample: already done, skipped"
  exit 0
fi
rm -rf "$out"           # an unfinished earlier attempt
mkdir -p "$out"

source /etc/profile.d/modules.sh
module load cutadapt/5.2
module load STAR/2.7.10b
module load samtools
ulimit -n 4096

echo "[$(date '+%F %T')] $project $sample ($n_runs runs; $description) on $(hostname), $THREADS threads"
IFS=',' read -r -a files <<<"$fastqs"
for f in "${files[@]}"; do [ -s "$f" ] || { echo "missing $f" >&2; exit 1; }; echo "reads: $f"; done

trimmed=$out/$sample.trimmed.fq.gz
cat "${files[@]}" | cutadapt -j "$THREADS" -n 2 -g '^NNNNGGG' -a AGATCGGAAGAGC --poly-a -q 20 -m 20 \
  -o "$trimmed" - > "$out/$sample.cutadapt.log"
grep -E 'Total reads processed|Reads written' "$out/$sample.cutadapt.log"

STAR --readFilesIn "$trimmed" --readFilesCommand zcat --genomeDir "$GENOME_DIR" --runThreadN "$THREADS" \
  --outSAMtype BAM SortedByCoordinate --outFileNamePrefix "$out/$sample." \
  --outSAMprimaryFlag OneBestScore --outFilterMultimapNmax 20 --outFilterMismatchNoverLmax 0.1 \
  --outFilterType BySJout --alignSJoverhangMin 8 --alignSJDBoverhangMin 1 --outFilterMismatchNmax 999 \
  --alignIntronMin 20 --alignIntronMax 1000000 \
  --limitBAMsortRAM 10000000000 --outSAMattributes NH HI MD AS nM \
  --outWigType bedGraph --outWigStrand Stranded
samtools index -@ "$THREADS" "$out/$sample.Aligned.sortedByCoord.out.bam"
rm -f "$trimmed"
grep -E 'Number of input reads|Uniquely mapped reads %|% of reads mapped to multiple loci|% of reads mapped to too many loci|% of reads unmapped: too short' \
  "$out/$sample.Log.final.out"
echo "[$(date '+%F %T')] $project $sample done"
