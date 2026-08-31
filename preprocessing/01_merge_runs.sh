#!/usr/bin/env bash
set -euo pipefail

# Fusionne les deux runs de séquençage et simplifie les noms d'échantillon.
#
#   data/raw/<RUN>/Sample_*/  ->  data/01_merged/<nom>/<nom>.fastq.gz
#
# Les deux runs portent sur la même librairie. La concaténation augmente la
# profondeur ; l'analyse travaillant sur des abondances relatives au sein d'un
# échantillon, elle ne biaise pas les comparaisons entre lignées.

source "$(dirname "${BASH_SOURCE[0]}")/config.sh"

banner "01 -- Fusion des runs"
snapshot_config

need_dir "$RUN1"
need_dir "$RUN2"
mkdir -p "$DIR_MERGED" "$DIR_LOGS"

LOG="$DIR_LOGS/01_merge_runs.log"
: > "$LOG"

shopt -s nullglob

# Passe 1 : vérifier tous les noms avant d'écrire quoi que ce soit. Un nom non
# reconnu produirait sinon un dossier INCONNU sans que rien ne le signale.
bad_names=()
for sample_dir in "$RUN1"/Sample_*; do
  sample_name="$(basename "$sample_dir")"
  simple="$(simplify_name "$sample_name")"
  [[ "$simple" == *INCONNU* ]] && bad_names+=("$sample_name -> $simple")
done

if (( ${#bad_names[@]} > 0 )); then
  err "${#bad_names[@]} nom(s) non reconnu(s) :"
  printf '  %s\n' "${bad_names[@]}" | tee -a "$LOG" >&2
  err "corriger simplify_name() dans lib.sh ; rien n'a été écrit"
  exit 1
fi

log "noms vérifiés" | tee -a "$LOG"

# Passe 2 : fusion.
MANIFEST="$DIR_MERGED/MANIFEST.tsv"
echo -e "sample_original\tsample_simplifie\tfastq_run1\tfastq_run2\ttaille_octets" > "$MANIFEST"

n_ok=0
n_skip=0

for sample_dir in "$RUN1"/Sample_*; do
  sample_name="$(basename "$sample_dir")"
  dir2="$RUN2/$sample_name"

  if [[ ! -d "$dir2" ]]; then
    log "  saut $sample_name : absent du run 2" | tee -a "$LOG"
    n_skip=$((n_skip + 1))
    continue
  fi

  fq1=$(find "$sample_dir" -maxdepth 1 -name '*.fastq.gz' ! -name '*.md5' | head -n 1)
  fq2=$(find "$dir2"       -maxdepth 1 -name '*.fastq.gz' ! -name '*.md5' | head -n 1)

  if [[ -z "${fq1:-}" || -z "${fq2:-}" ]]; then
    log "  saut $sample_name : FASTQ manquant" | tee -a "$LOG"
    n_skip=$((n_skip + 1))
    continue
  fi

  simple="$(simplify_name "$sample_name")"
  mkdir -p "$DIR_MERGED/$simple"
  out="$DIR_MERGED/$simple/${simple}.fastq.gz"

  cat "$fq1" "$fq2" > "$out"

  size=$(wc -c < "$out" | tr -d ' ')
  echo -e "${sample_name}\t${simple}\t${fq1}\t${fq2}\t${size}" >> "$MANIFEST"
  log "  $sample_name -> $simple ($((size / 1024 / 1024)) Mo)" | tee -a "$LOG"
  n_ok=$((n_ok + 1))
done

banner "01 terminé"
log "  fusionnés : $n_ok"
log "  sautés    : $n_skip"
log "  manifeste : $MANIFEST"

(( n_ok > 0 )) || { err "aucun échantillon fusionné"; exit 1; }
