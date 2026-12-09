#!/usr/bin/bash
## Build expression bundles (EXPRESSION_BUNDLE_SPEC.md, moop website repo) for experiments listed in experiments.tsv.
##
##   make_bundle.sh <experiment> [<experiment> ...]   these experiments
##   make_bundle.sh --all                             every experiment in experiments.tsv
##   make_bundle.sh --sbatch <same arguments>         submit the same run to Slurm instead
##
## Options:
##   --draft-only  draft samples.tsv / experiment.json / review.tsv only; no counting
##   --recount     count again even when featureCounts output for the same samples, GTF and settings exists
##   --conf <file> the settings file (below)
##
## experiments.tsv: one row per experiment (columns described at the top of experiments.tsv.example).
## '-' in a column means its default: gtf - = $MOOP_DATA/<organism>/<assembly>/<gene_set>/genes.gtf,
## sheet/master - = none, names - = sheet, strand - = auto.
##
## A public project (PRJ...) has its ENA run report downloaded, so its sample names are checked against
## the runs their FASTQs came from, as the core's Sample_Report.csv does for in-house runs.
##
## Per experiment:
##   1. draft_expression_metadata.pl -> samples.tsv + experiment.json (only if absent: they are edited by
##      hand), review.tsv (always). A label shift in the sheet stops that experiment here.
##   2. count_expression.pl -> counts.tsv, tpm.tsv, qc.tsv, provenance.json (strand decided per sample).
##   3. check_expression_bundle.pl -> the site's rules (ids are genes of the gene set, samples = columns, ...).
## Bundles go to $MOOP_DATA/<organism>/<assembly>/<gene_set>/expression/<experiment>/, where copy2moop
## finds them. Edit samples.tsv (groups, display order, dropped samples) and rerun: the counts are
## reused, so a rerun after an edit takes seconds.
##
## Settings (expression.conf; copy expression.conf.example), found in this order:
##   --conf <file>, then $EXPRESSION_CONF, then ./expression.conf in the folder you run from.
## Keep it in the working folder (like OMA_v2/ and orthofinder_v2/), not in the repository: it and
## experiments.tsv hold the data paths. The working folder also holds the downloaded sheets, the
## Slurm logs and the featureCounts output; the build data folder gets only the finished bundles.
set -euo pipefail

usage() {
  awk 'NR > 1 && /^##/ { sub(/^## ?/, ""); print; next } NR > 1 { exit }' "${BASH_SOURCE[0]}"
  exit "${1:-1}"
}

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

ALL=false; SBATCH=false; DRAFT_ONLY=false; RECOUNT=(); NAMES=(); ARGS=("$@"); CONF_ARG=
while [ $# -gt 0 ]; do
  case "$1" in
    --all)        ALL=true ;;
    --sbatch)     SBATCH=true ;;
    --draft-only) DRAFT_ONLY=true ;;
    --recount)    RECOUNT=(--recount) ;;
    --conf)       CONF_ARG=${2:?--conf needs a file}; shift ;;
    -h|--help)    usage 0 ;;
    -*)           echo "Unknown option: $1" >&2; usage 1 ;;
    *)            NAMES+=("$1") ;;
  esac
  shift
done
$ALL || [ "${#NAMES[@]}" -gt 0 ] || usage 1
$ALL && [ "${#NAMES[@]}" -gt 0 ] && { echo "--all takes no experiment names" >&2; exit 1; }

EXPRESSION_CONF=${CONF_ARG:-${EXPRESSION_CONF:-$PWD/expression.conf}}
[ -r "$EXPRESSION_CONF" ] || { echo "ERROR: no settings file $EXPRESSION_CONF (run from the working folder, or give --conf; see expression.conf.example)" >&2; exit 1; }
EXPRESSION_CONF=$(cd "$(dirname "$EXPRESSION_CONF")" && pwd)/$(basename "$EXPRESSION_CONF")
# shellcheck disable=SC1090
source "$EXPRESSION_CONF"
: "${MOOP_DATA:?set MOOP_DATA in $EXPRESSION_CONF}"
: "${EXPERIMENTS:?set EXPERIMENTS in $EXPRESSION_CONF}"
SHEET_CACHE=${SHEET_CACHE:?set SHEET_CACHE in $EXPRESSION_CONF}
COUNTS_WORK=${COUNTS_WORK:?set COUNTS_WORK in $EXPRESSION_CONF}
THREADS=${SLURM_CPUS_PER_TASK:-${THREADS:-8}}
[ -r "$EXPERIMENTS" ] || { echo "ERROR: no experiment list $EXPERIMENTS (copy experiments.tsv.example)" >&2; exit 1; }

if $SBATCH; then
  LOG_DIR=${LOG_DIR:?set LOG_DIR in $EXPRESSION_CONF}
  mkdir -p "$LOG_DIR"
  PASS=()
  for arg in "${ARGS[@]}"; do
    [ "$arg" = --sbatch ] || PASS+=("$(printf '%q' "$arg")")
  done
  exec sbatch --job-name=expr_bundle --cpus-per-task="${SBATCH_CPUS:-8}" --mem="${SBATCH_MEM:-16G}" \
    --time="${SBATCH_TIME:-12:00:00}" --output="$LOG_DIR/expr_bundle_%j.log" \
    --export=ALL,EXPRESSION_CONF="$EXPRESSION_CONF" \
    --wrap="$(printf '%q' "$HERE/make_bundle.sh") ${PASS[*]}"
fi

log() { echo "[$(date '+%F %T')] $*"; }

## experiments.tsv rows (comments and the header skipped), tab-separated; '-' means none
ROWS=()
while IFS= read -r line; do
  ROWS+=("$line")
done < <(awk -F'\t' '/^#/ || /^[[:space:]]*$/ || $1 == "experiment" { next } { print }' "$EXPERIMENTS")

row_for() {
  local name=$1 row
  for row in "${ROWS[@]}"; do
    [ "${row%%$'\t'*}" = "$name" ] && { printf '%s\n' "$row"; return 0; }
  done
  return 1
}

if $ALL; then
  for row in "${ROWS[@]}"; do NAMES+=("${row%%$'\t'*}"); done
fi

## A Google Sheets URL is downloaded once per sheet per day into SHEET_CACHE; a file is used as it is.
declare -A SHEET_DONE=()
sheet_file() {
  local sheet=$1 id gid out
  if [[ "$sheet" != https://docs.google.com/spreadsheets/d/* ]]; then
    [ -r "$sheet" ] || { echo "ERROR: sheet file $sheet not readable" >&2; return 1; }
    printf '%s\n' "$sheet"; return 0
  fi
  id=${sheet#https://docs.google.com/spreadsheets/d/}; id=${id%%/*}
  gid=0
  [[ "$sheet" =~ gid=([0-9]+) ]] && gid=${BASH_REMATCH[1]}
  out=$SHEET_CACHE/${id}_${gid}_$(date +%F).tsv
  if [ -z "${SHEET_DONE[$out]:-}" ]; then
    mkdir -p "$SHEET_CACHE"
    curl -sfL "https://docs.google.com/spreadsheets/d/$id/export?format=tsv&gid=$gid" -o "$out.tmp" \
      || { echo "ERROR: cannot download the sheet $id (gid $gid); is it shared for viewing?" >&2; rm -f "$out.tmp"; return 1; }
    head -1 "$out.tmp" | grep -q '^TRACK_ID' \
      || { echo "ERROR: $id gid $gid is not the track sheet (no TRACK_ID header)" >&2; rm -f "$out.tmp"; return 1; }
    mv "$out.tmp" "$out"
    SHEET_DONE[$out]=1
  fi
  printf '%s\n' "$out"
}

## A public project (PRJNA/PRJEB/PRJDB...) gets its ENA run report, once per project per day, into SHEET_CACHE:
## the drafter checks each sample's sheet name against the run its FASTQ came from (SRR... -> ENA sample title).
ena_file() {
  local project=$1 out
  out=$SHEET_CACHE/ena_${project}_$(date +%F).tsv
  if [ ! -s "$out" ]; then
    mkdir -p "$SHEET_CACHE"
    curl -sfL "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$project&result=read_run&fields=run_accession,sample_accession,sample_title,study_title,library_strategy&format=tsv" -o "$out.tmp" \
      || { echo "ERROR: cannot download the ENA run report for $project" >&2; rm -f "$out.tmp"; return 1; }
    head -1 "$out.tmp" | grep -q '^run_accession' \
      || { echo "ERROR: ENA gave no run report for $project" >&2; rm -f "$out.tmp"; return 1; }
    mv "$out.tmp" "$out"
  fi
  printf '%s\n' "$out"
}

command -v featureCounts >/dev/null 2>&1 || {
  command -v module >/dev/null 2>&1 || source /etc/profile.d/modules.sh
  module load "${FEATURECOUNTS_MODULE:-subread/2.0.2}"
}

FAILED=()
for name in "${NAMES[@]}"; do
  row=$(row_for "$name") || { log "FAIL  $name — not in $EXPERIMENTS"; FAILED+=("$name"); continue; }
  IFS=$'\t' read -r exp organism assembly gene_set project alignments gtf sheet master names strand <<<"$row"
  [[ "$exp" =~ ^[A-Za-z0-9_.-]+$ ]] || { log "FAIL  $exp — experiment names use letters, digits, _ . - only"; FAILED+=("$exp"); continue; }
  gs_dir=$MOOP_DATA/$organism/$assembly/$gene_set
  [ -d "$gs_dir" ] || { log "FAIL  $exp — no gene set build folder $gs_dir"; FAILED+=("$exp"); continue; }
  bundle=$gs_dir/expression/$exp
  ## '-' = the gene set's own genes.gtf in the build folder (built from its genes.gff), so the counts are
  ## on exactly the gene models MOOP loaded
  if [ -z "${gtf:-}" ] || [ "$gtf" = - ]; then
    gtf=$gs_dir/genes.gtf
  fi
  [ -s "$gtf" ] || { log "FAIL  $exp — no GTF at $gtf"; FAILED+=("$exp"); continue; }
  log "==== $exp  ($organism $assembly $gene_set, project $project)"

  draft=(perl "$HERE/draft_expression_metadata.pl" --project "$project" --alignments "$alignments" --out "$bundle")
  if [ -n "${sheet:-}" ] && [ "$sheet" != - ]; then
    sheet_path=$(sheet_file "$sheet") || { log "FAIL  $exp — sheet"; FAILED+=("$exp"); continue; }
    draft+=(--sheet "$sheet_path")
  fi
  [ -n "${master:-}" ] && [ "$master" != - ] && draft+=(--master "$master")
  if [[ "$project" =~ ^PRJ[A-Z]{2}[0-9]+$ ]]; then
    ena_path=$(ena_file "$project") || { log "FAIL  $exp — ENA report"; FAILED+=("$exp"); continue; }
    draft+=(--ena "$ena_path")
  fi
  [ -n "${names:-}" ] && [ "$names" != - ] && draft+=(--names "$names")
  "${draft[@]}" || { log "FAIL  $exp — drafting stopped (above); nothing counted"; FAILED+=("$exp"); continue; }

  if ! $DRAFT_ONLY; then
    count=(perl "$HERE/count_expression.pl" --bundle "$bundle" --alignments "$alignments" --gtf "$gtf"
           --work "$COUNTS_WORK/$organism/$assembly/$gene_set/$exp" --threads "$THREADS" "${RECOUNT[@]}")
    [ -n "${strand:-}" ] && [ "$strand" != - ] && count+=(--strand "$strand")
    "${count[@]}" || { log "FAIL  $exp — counting failed (above)"; FAILED+=("$exp"); continue; }
    ## the site's rules (what copy2moop will also check before sending)
    perl "$HERE/check_expression_bundle.pl" "$bundle" \
      || { log "FAIL  $exp — the bundle checker found errors (above); copy2moop will not send it"; FAILED+=("$exp"); continue; }
  fi
  n_review=$(( $(wc -l < "$bundle/review.tsv") - 1 ))
  log "OK    $exp — $bundle  (review.tsv: $n_review line(s) to look at)"
done

if [ "${#FAILED[@]}" -gt 0 ]; then
  log "FAILED: ${FAILED[*]}"
  exit 1
fi
