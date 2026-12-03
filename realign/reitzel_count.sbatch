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
#SBATCH --output=/n/sci/SCI-004223-SBGENOMES/dev/smr_dev/expression_v2/logs/count_reitzel_tagseq_%j.log
set -euo pipefail
source /etc/profile.d/modules.sh
module load subread/2.0.2
CFG=/n/sci/SCI-004223-SBGENOMES/dev/smr_dev/moop/moop-pipeline/config/expression
GS=/n/sci/SCI-004223-SBGENOMES/dev/smr_dev/moop/build_and_load_db/v2/data/Nematostella_vectensis/GCA_033964005.1/NV2
WORK=/n/sci/SCI-004223-SBGENOMES/dev/smr_dev/expression_v2/featurecounts/Nematostella_vectensis/GCA_033964005.1/NV2
for exp in Leach_light_removal Leach_light_colour Leach_in_situ_daily; do
  echo "[$(date '+%F %T')] $exp"
  perl "$CFG/count_expression.pl" --bundle "$GS/expression/$exp" --alignments /dev/null --gtf "$GS/genes.gtf" \
    --work "$WORK/$exp" --threads "${SLURM_CPUS_PER_TASK:-8}"
  perl "$CFG/check_expression_bundle.pl" "$GS/expression/$exp"
done
echo "[$(date '+%F %T')] done"
