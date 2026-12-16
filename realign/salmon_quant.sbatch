#!/usr/bin/bash
## Davies et al. 2017 Smed embryogenesis (PRJNA324545): salmon quant of each of the 40 single-end runs against the
## 36,035 smed_20140614 transcripts. Methods: METHODS.md.
##
##   sbatch salmon_quant.sbatch          one array task per run (runs.tsv line); finished runs are skipped
##
## Index (built 2026-12-02 in-session, salmon 2.5.1):
##   transcripts.fa = smed_20140614/transcript.nt.fa with headers cut to the id (SMED30015584); md5s in transcripts.md5
##   salmon index -t transcripts.fa -i salmon_index_k25 -k 25 -p 4      (k 25: reads are 50/51 bp; no duplicates)
## Quant: -l A (salmon decides the library type and reports it in lib_format_counts.json), selective alignment
## (salmon's default), single-end, no bias models.
## Output: quant/<sample_id>/ (quant.sf, lib_format_counts.json, aux_info/meta_info.json, logs/).
#SBATCH --job-name=Claude_smr_davies_salmon
#SBATCH --array=1-40%10
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=4:00:00
#SBATCH --output=logs/salmon_davies_%A_%a.log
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
: "${DAVIES_WORK:?set DAVIES_WORK in $EXPRESSION_CONF}"
: "${DAVIES_READS:?set DAVIES_READS in $EXPRESSION_CONF}"
WORK=$DAVIES_WORK
READS=$DAVIES_READS
THREADS=${SLURM_CPUS_PER_TASK:-8}

line=$(tail -n +2 "$READS/runs.tsv" | sed -n "${SLURM_ARRAY_TASK_ID}p")
[ -n "$line" ] || { echo "no run line ${SLURM_ARRAY_TASK_ID}" >&2; exit 1; }
sample=$(cut -f1 <<<"$line")
srr=$(cut -f6 <<<"$line")
fastq=$READS/fastq/$srr.fastq.gz
[ -s "$fastq" ] && [ -s "$READS/fastq/$srr.ok" ] || { echo "$sample $srr: reads not downloaded/checked yet" >&2; exit 1; }

out=$WORK/quant/$sample
if [ -s "$out/quant.sf" ] && [ -s "$out/lib_format_counts.json" ]; then
  echo "$sample $srr: done earlier, skipped"
  exit 0
fi
rm -rf "$out"
mkdir -p "$out"

source /etc/profile.d/modules.sh
module load salmon/2.5.1
echo "[$(date '+%F %T')] $sample $srr on $(hostname): $(salmon --version 2>&1 | tail -1)"
salmon quant -i "$WORK/salmon_index_k25" -l A -r "$fastq" -p "$THREADS" -o "$out"
echo "$srr" > "$out/run_accession"
grep -hE '"(expected_format|compatible_fragment_ratio|num_assigned_fragments)"' "$out/lib_format_counts.json" || true
grep -hE '"(num_processed|num_mapped|percent_mapped)"' "$out/aux_info/meta_info.json" || true
echo "[$(date '+%F %T')] $sample done"
