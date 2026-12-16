#!/usr/bin/bash
## Realign the Smith Woods Hole RNA-seq libraries (WH_Bell_1912_5613, WH_Bell_1912_5981) as proper pairs.
## The first STAR runs (star_alignments/alignments) aligned read 1 and read 2 of each library as two
## separate single-end samples. Here each library is one STAR run with both mates.
##
## One array task per line of libraries.tsv (45 libraries: 6 early-embryo + 39 hourly):
##   sbatch realign_smith_paired.sbatch
## Rerun the same command after a failure: finished libraries (Log.final.out present) are skipped.
##
## STAR options are the ones from star_alignments/makeRunFiles.sh (stranded branch), except:
##   - STAR 2.7.10b, not 2.7.3a: the genome index in SBNVEC/genomes/Nvec200 is versionGenome 2.7.4a, which
##     2.7.3a refuses (tested 2026-12-02); 2.7.10b loads it and maps 71% of a 1000-pair test uniquely.
##   - 16 threads instead of 40.
## Output: out/<project>/<library>/<library>.Aligned.sortedByCoord.out.bam (+ .bai, Log.*, SJ, bedGraphs).
#SBATCH --job-name=realign_smith
#SBATCH --array=1-45%10
#SBATCH --cpus-per-task=16
#SBATCH --mem=40G
#SBATCH --time=12:00:00
#SBATCH --output=logs/realign_smith_%A_%a.log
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
: "${NVEC_RAW:?set NVEC_RAW in $EXPRESSION_CONF}"
## Table paths are relative to a read folder from the settings (the repo's tables) or absolute (older copies)
under() {
  local root=$1 list=$2 part out=()
  IFS=',' read -r -a parts <<<"$list"
  for part in "${parts[@]}"; do [[ $part == /* ]] || part=$root/$part; out+=("$part"); done
  (IFS=','; echo "${out[*]}")
}
WORK=$REALIGN_WORK
GENOME_DIR=$NVEC_STAR_INDEX
LIBRARIES=$WORK/libraries.tsv
THREADS=${SLURM_CPUS_PER_TASK:-16}

## the Nth library line (comments skipped)
line=$(grep -v '^#' "$LIBRARIES" | sed -n "${SLURM_ARRAY_TASK_ID}p")
[ -n "$line" ] || { echo "no library line ${SLURM_ARRAY_TASK_ID} in $LIBRARIES" >&2; exit 1; }
IFS=$'\t' read -r project library read1 read2 <<<"$line"
[ -n "$read1" ] && [ -n "$read2" ] || { echo "$project $library: missing read files" >&2; exit 1; }
read1=$(under "$NVEC_RAW" "$read1")
read2=$(under "$NVEC_RAW" "$read2")

out=$WORK/out/$project/$library
if [ -s "$out/$library.Log.final.out" ] && [ -s "$out/$library.Aligned.sortedByCoord.out.bam" ]; then
  echo "$project $library: already done, skipped"
  exit 0
fi
rm -rf "$out"           # an unfinished earlier attempt
mkdir -p "$out"

source /etc/profile.d/modules.sh
module load STAR/2.7.10b
module load samtools
ulimit -n 4096

echo "[$(date '+%F %T')] $project $library on $(hostname), $THREADS threads"
echo "R1: $read1"
echo "R2: $read2"
STAR --readFilesIn "$read1" "$read2" --genomeDir "$GENOME_DIR" --runThreadN "$THREADS" \
  --outSAMtype BAM SortedByCoordinate --outFileNamePrefix "$out/$library." \
  --outSAMprimaryFlag OneBestScore --outFilterMultimapNmax 20 --outFilterMismatchNoverLmax 0.1 \
  --outFilterType BySJout --alignSJoverhangMin 8 --alignSJDBoverhangMin 1 --outFilterMismatchNmax 999 \
  --alignIntronMin 20 --alignIntronMax 1000000 --alignMatesGapMax 1000000 --readFilesCommand zcat \
  --limitBAMsortRAM 10000000000 --outSAMattributes NH HI MD AS nM \
  --outWigType bedGraph --outWigStrand Stranded
samtools index -@ "$THREADS" "$out/$library.Aligned.sortedByCoord.out.bam"
grep -E 'Number of input reads|Uniquely mapped reads %|% of reads mapped to multiple loci|% of reads unmapped: too short' \
  "$out/$library.Log.final.out"
echo "[$(date '+%F %T')] $project $library done"
