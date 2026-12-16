#!/usr/bin/bash
## Realign interleaved paired-end FASTQs (both mates in one file, SRA fastq-dump style: SRR.1, SRR.1, SRR.2, ...)
## as proper pairs. The first STAR runs aligned these files as single-end reads (Technau PRJNA200689).
## One array task per line of interleaved_libraries.tsv:   sbatch realign_interleaved_paired.sbatch
## Rerun after a failure: finished libraries are skipped.
##
## The file is read twice at once: one stream gives the odd records (mate 1), one the even (mate 2). The mate-1
## stream also checks that every pair has one name, and a mismatch fails the task.
## STAR options as star_alignments/makeRunFiles.sh (stranded branch); STAR 2.7.10b (the SBNVEC Nvec200 index
## is versionGenome 2.7.4a, which 2.7.3a refuses); 16 threads. Tested 2026-12-02 on 100,000 pairs of SRR836050.
#SBATCH --job-name=realign_interleaved
#SBATCH --array=1-7%7
#SBATCH --cpus-per-task=16
#SBATCH --mem=40G
#SBATCH --time=12:00:00
#SBATCH --output=logs/realign_interleaved_%A_%a.log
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
LIBRARIES=$WORK/interleaved_libraries.tsv
THREADS=${SLURM_CPUS_PER_TASK:-16}

line=$(grep -v '^#' "$LIBRARIES" | sed -n "${SLURM_ARRAY_TASK_ID}p")
[ -n "$line" ] || { echo "no library line ${SLURM_ARRAY_TASK_ID} in $LIBRARIES" >&2; exit 1; }
IFS=$'\t' read -r project library fastq <<<"$line"
fastq=$(under "$NVEC_RAW" "$fastq")
[ -s "$fastq" ] || { echo "$project $library: no FASTQ $fastq" >&2; exit 1; }

out=$WORK/out/$project/$library
if [ -s "$out/$library.Log.final.out" ] && [ -s "$out/$library.Aligned.sortedByCoord.out.bam.bai" ]; then
  echo "$project $library: already done, skipped"; exit 0
fi
rm -rf "$out"; mkdir -p "$out"
mismatch=$out/.mate_name_mismatch

source /etc/profile.d/modules.sh
module load STAR/2.7.10b
module load samtools
ulimit -n 4096

## mate 1 = records 1,3,5...; also checks each pair's two names (first word, up to the read number)
mate1() {
  zcat "$fastq" | awk -v flag="$mismatch" '
    NR % 4 == 1 { rec++; split($1, parts, " "); name = parts[1]
                  if (rec % 2 == 1) { first = name } else if (name != first && !bad) { print first " / " name > flag; bad = 1 } }
    rec % 2 == 1'
}
mate2() { zcat "$fastq" | awk 'NR % 4 == 1 { rec++ } rec % 2 == 0'; }

echo "[$(date '+%F %T')] $project $library on $(hostname), $THREADS threads: $fastq (interleaved)"
STAR --readFilesIn <(mate1) <(mate2) --genomeDir "$GENOME_DIR" --runThreadN "$THREADS" \
  --outSAMtype BAM SortedByCoordinate --outFileNamePrefix "$out/$library." \
  --outSAMprimaryFlag OneBestScore --outFilterMultimapNmax 20 --outFilterMismatchNoverLmax 0.1 \
  --outFilterType BySJout --alignSJoverhangMin 8 --alignSJDBoverhangMin 1 --outFilterMismatchNmax 999 \
  --alignIntronMin 20 --alignIntronMax 1000000 --alignMatesGapMax 1000000 \
  --limitBAMsortRAM 10000000000 --outSAMattributes NH HI MD AS nM \
  --outWigType bedGraph --outWigStrand Stranded
if [ -s "$mismatch" ]; then
  echo "FAILED: mates out of step in $fastq: $(cat "$mismatch")" >&2
  rm -f "$out/$library.Aligned.sortedByCoord.out.bam"
  exit 1
fi
samtools index -@ "$THREADS" "$out/$library.Aligned.sortedByCoord.out.bam"
grep -E 'Number of input reads|Uniquely mapped reads %|% of reads mapped to multiple loci|% of reads unmapped: too short' \
  "$out/$library.Log.final.out"
echo "[$(date '+%F %T')] $project $library done"
