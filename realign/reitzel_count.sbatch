#!/usr/bin/bash
## Count + check the three Reitzel 3' Tag-Seq bundles drafted by draft_reitzel_tagseq.py (BAMs in realign/out,
## so make_bundle.sh's drafter cannot run on them; this does make_bundle.sh's count + check steps).
## Unit CPM (experiment.json), so no gene lengths are used. Strand is decided per sample (Tag-Seq reads are sense).
##   sbatch count_reitzel_tagseq.sbatch
## Rerun after a failure: finished featureCounts passes are reused.
#SBATCH --job-name=Claude_smr_count_reitzel
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=logs/count_reitzel_tagseq_%j.log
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
: "${EXPRESSION_REPO:?set EXPRESSION_REPO in $EXPRESSION_CONF}"
: "${MOOP_DATA:?set MOOP_DATA in $EXPRESSION_CONF}"
: "${COUNTS_WORK:?set COUNTS_WORK in $EXPRESSION_CONF}"
source /etc/profile.d/modules.sh
module load subread/2.0.2
CFG=$EXPRESSION_REPO
GS=$MOOP_DATA/Nematostella_vectensis/GCA_033964005.1/NV2
WORK=$COUNTS_WORK/Nematostella_vectensis/GCA_033964005.1/NV2
for exp in Leach_light_removal Leach_light_colour Leach_in_situ_daily; do
  echo "[$(date '+%F %T')] $exp"
  perl "$CFG/count_expression.pl" --bundle "$GS/expression/$exp" --alignments /dev/null --gtf "$GS/genes.gtf" \
    --work "$WORK/$exp" --threads "${SLURM_CPUS_PER_TASK:-8}"
  perl "$CFG/check_expression_bundle.pl" "$GS/expression/$exp"
done
echo "[$(date '+%F %T')] done"
