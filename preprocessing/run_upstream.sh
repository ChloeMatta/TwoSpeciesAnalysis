#!/usr/bin/env bash
set -euo pipefail

# Enchaîne les quatre étapes du prétraitement, du FASTQ brut aux tables
# combinées. Chaque étape saute ce qui est déjà fait, sauf avec --force.

source "$(dirname "${BASH_SOURCE[0]}")/config.sh"

STEPS=(01 02 03 04)

declare -A STEP_NAME=(
  [01]="Fusion des runs"
  [02]="Séparation par espèce"
  [03]="Extraction et clustering"
  [04]="Assemblage des séries temporelles"
)

declare -A STEP_CMD=(
  [01]="bash $PIPELINE_DIR/01_merge_runs.sh"
  [02]="python3 $PIPELINE_DIR/02_split_by_species.py"
  [03]="bash $PIPELINE_DIR/03_extract_and_cluster.sh"
  [04]="bash $PIPELINE_DIR/04_combine_timepoints.sh"
)

declare -A STEP_OUT=(
  [01]="$DIR_MERGED"
  [02]="$DIR_SPLIT"
  [03]="$DIR_BARTENDER"
  [04]="$DIR_COMBINED"
)

usage() {
  cat <<'EOF'
Usage : run_upstream.sh [étapes] [options]

  01 02 03 04     n'exécuter que ces étapes
  --from 03       reprendre à partir de cette étape
  --list          lister les étapes et leurs sorties
  --force         tout retraiter
  --dry-run       afficher sans exécuter
EOF
}

FORCE=false
DRY_RUN=false
SELECTED=()

while (( $# > 0 )); do
  case "$1" in
    --list)
      for s in "${STEPS[@]}"; do
        printf '  %s  %-38s -> %s\n' "$s" "${STEP_NAME[$s]}" "${STEP_OUT[$s]}"
      done
      exit 0 ;;
    --from)
      shift
      seen=false
      for s in "${STEPS[@]}"; do
        [[ "$s" == "${1:-}" ]] && seen=true
        $seen && SELECTED+=("$s")
      done
      (( ${#SELECTED[@]} > 0 )) || { err "étape inconnue : ${1:-}"; exit 1; } ;;
    --force)   FORCE=true ;;
    --dry-run) DRY_RUN=true ;;
    -h|--help) usage; exit 0 ;;
    0[1-4])    SELECTED+=("$1") ;;
    *) err "argument inconnu : $1"; usage >&2; exit 1 ;;
  esac
  shift
done

(( ${#SELECTED[@]} > 0 )) || SELECTED=("${STEPS[@]}")

# Vérifier les binaires avant de commencer, plutôt qu'après deux heures
# d'extraction.
for s in "${SELECTED[@]}"; do
  case "$s" in
    02) need python3 ;;
    03) need bartender_extractor_com; need bartender_single_com; need python3 ;;
    04) need bartender_combiner_com ;;
  esac
done

mkdir -p "$DIR_LOGS"
STAMP="$(date '+%Y%m%d_%H%M%S')"
RUN_LOG="$DIR_LOGS/run_upstream_${STAMP}.log"
RUN_SUMMARY="$DIR_LOGS/run_upstream_${STAMP}_summary.tsv"

echo -e "etape\tnom\tstatut\tduree_sec" > "$RUN_SUMMARY"

banner "Prétraitement -- étapes ${SELECTED[*]}"
{
  log "racine  : $PROJECT_ROOT"
  log "force   : $FORCE"
  log "journal : $RUN_LOG"
} | tee -a "$RUN_LOG"

snapshot_config

t_start=$(date +%s)
n_done=0

for s in "${SELECTED[@]}"; do
  cmd="${STEP_CMD[$s]}"
  $FORCE && cmd="$cmd --force"

  echo | tee -a "$RUN_LOG"
  banner "Étape $s -- ${STEP_NAME[$s]}" | tee -a "$RUN_LOG"

  if $DRY_RUN; then
    log "  $cmd" | tee -a "$RUN_LOG"
    echo -e "${s}\t${STEP_NAME[$s]}\tdry_run\t0" >> "$RUN_SUMMARY"
    continue
  fi

  t0=$(date +%s)

  if $cmd 2>&1 | tee -a "$RUN_LOG"; then
    dt=$(( $(date +%s) - t0 ))
    log "étape $s terminée en $((dt / 60)) min $((dt % 60)) s" | tee -a "$RUN_LOG"
    echo -e "${s}\t${STEP_NAME[$s]}\tok\t${dt}" >> "$RUN_SUMMARY"
    n_done=$((n_done + 1))
  else
    dt=$(( $(date +%s) - t0 ))
    echo -e "${s}\t${STEP_NAME[$s]}\techec\t${dt}" >> "$RUN_SUMMARY"
    err "étape $s en échec après $((dt / 60)) min ; voir $RUN_LOG"
    exit 1
  fi
done

total=$(( $(date +%s) - t_start ))
echo | tee -a "$RUN_LOG"
{
  banner "Prétraitement terminé"
  log "  étapes : $n_done / ${#SELECTED[@]}"
  log "  durée  : $((total / 3600)) h $(((total % 3600) / 60)) min"
  log "  bilan  : $RUN_SUMMARY"
} | tee -a "$RUN_LOG"
