#!/usr/bin/bash
## Download the Davies 2017 embryo RNA-seq reads (PRJNA324545, 40 single-end runs) from NCBI SRA
## and write fastq/<SRR>.fastq.gz.
## runs.tsv lists each run (checked 2026-12-02 against the GEO/SRA records, now davies_2017_runs.tsv:
## GSM and read count match for all 40).
##
##   bash download.sh            in a session (rerun after an interruption: finished runs are skipped)
##   sbatch download.sh          as a job
##
## Per run: the .sra from NCBI's open-data bucket (ENA's FASTQ server gave ~20 kB/s on 2026-12-02; NCBI ~40 MB/s),
## fasterq-dump, then the number of reads must equal runs.tsv read_count, then pigz. The .sra is deleted after.
## A run is done when fastq/<SRR>.fastq.gz and fastq/<SRR>.ok exist (.ok holds the read count).
#SBATCH --job-name=Claude_smr_davies_download
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --output=logs/davies_download_%j.log
## Submit from the working folder (expression.conf, logs/ there).
set -uo pipefail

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
: "${DAVIES_READS:?set DAVIES_READS in $EXPRESSION_CONF}"
HERE=$DAVIES_READS
PARALLEL=${PARALLEL:-3}
cd "$HERE" || exit 1
source /etc/profile.d/modules.sh
module load sratoolkit/3.2.0
mkdir -p fastq work

fetch_one() {
  local srr=$1 expected=$2
  local work=work/$srr
  if [ -s "fastq/$srr.fastq.gz" ] && [ -s "fastq/$srr.ok" ]; then
    echo "$srr: done earlier"
    return 0
  fi
  rm -rf "$work"
  mkdir -p "$work"
  local try ok=0
  for try in 1 2 3; do
    if curl -s -f --retry 5 -o "$work/$srr.sra" "https://sra-pub-run-odp.s3.amazonaws.com/sra/$srr/$srr"; then
      ok=1
      break
    fi
    echo "$srr: download failed (try $try)" >&2
    sleep 30
  done
  [ "$ok" = 1 ] || { echo "$srr: FAILED download" >&2; return 1; }
  if ! fasterq-dump -e 2 -t "$work/tmp" -O "$work" "$work/$srr.sra" > "$work/dump.log" 2>&1; then
    echo "$srr: FAILED fasterq-dump: $(tail -2 "$work/dump.log" | tr '\n' ' ')" >&2
    return 1
  fi
  local lines reads
  lines=$(wc -l < "$work/$srr.fastq")
  reads=$(( lines / 4 ))
  if [ "$reads" != "$expected" ]; then
    echo "$srr: FAILED read count $reads, expected $expected" >&2
    return 1
  fi
  pigz -p 2 -c "$work/$srr.fastq" > "fastq/$srr.fastq.gz.part" && mv "fastq/$srr.fastq.gz.part" "fastq/$srr.fastq.gz" \
    || { echo "$srr: FAILED compress" >&2; return 1; }
  echo "$reads" > "fastq/$srr.ok"
  rm -rf "$work"
  echo "$srr: OK, $reads reads"
}
export -f fetch_one

echo "[$(date '+%F %T')] start on $(hostname), $PARALLEL at a time"
tail -n +2 runs.tsv | awk -F'\t' '{print $6, $8}' \
  | xargs -n 2 -P "$PARALLEL" bash -c 'fetch_one "$0" "$1"'
n_done=$(ls fastq/*.ok 2>/dev/null | wc -l)
echo "[$(date '+%F %T')] $n_done of 40 runs downloaded, read counts checked"
[ "$n_done" -eq 40 ] && rmdir work 2>/dev/null
[ "$n_done" -eq 40 ]
