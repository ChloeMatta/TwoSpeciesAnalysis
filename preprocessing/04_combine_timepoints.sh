#!/usr/bin/env bash
set -euo pipefail

# Assemble les séries temporelles avec bartender_combiner_com.
#
#   data/03_bartender/<COND>_<CULT>_<REP>_<JOUR>/02_cluster/
#       -> data/combined/<COND>_<CULT>_<REP>/<serie>__<espece>_combined_cluster.csv
#
# Sortie du prétraitement, et entrée du pipeline R.
#
# T0 est commun à toutes les séries : elles partent de la même culture. Le
# recouvrement entre réplicats vaut donc 100 % à T0 par construction.
#
# Aucune exclusion de contrôle qualité n'est appliquée ici. Le combiner définit
# les clusters à partir de tous les points simultanément ; retirer un point
# avant le regroupement changerait l'identité des lignées et rendrait les
# séries incomparables. Les exclusions se font en aval, sur les colonnes.

source "$(dirname "${BASH_SOURCE[0]}")/config.sh"

FORCE=false
[[ "${1:-}" == "--force" ]] && FORCE=true

banner "04 -- Assemblage des séries temporelles"
snapshot_config

need bartender_combiner_com
need_dir "$DIR_BARTENDER"

mkdir -p "$DIR_COMBINED" "$DIR_LOGS"

LOG="$DIR_LOGS/04_combine_timepoints.log"
: > "$LOG"

MANIFEST="$DIR_COMBINED/MANIFEST.tsv"
echo -e "serie\tespece\trang\tpoint_temporel\tfichier_cluster\tfichier_quality" > "$MANIFEST"

SUMMARY="$DIR_COMBINED/COMBINE_SUMMARY.tsv"
echo -e "serie\tespece\tn_points\tn_lignees\tstatut" > "$SUMMARY"

cluster_file() {
  echo "$DIR_BARTENDER/$1/02_cluster/${1}__${2}_cluster_cluster.csv"
}

quality_file() {
  echo "$DIR_BARTENDER/$1/02_cluster/${1}__${2}_cluster_quality.csv"
}

t0_sample_for() {
  case "$1" in
    ecoli)      echo "$T0_ECOLI" ;;
    salmonella) echo "$T0_SALMONELLA" ;;
    *) err "espèce inconnue : $1"; exit 1 ;;
  esac
}

is_non_series() {
  local s="$1"
  for x in "${NON_SERIES_SAMPLES[@]}"; do
    [[ "$s" == "$x" ]] && return 0
  done
  return 1
}

# Séries déduites des dossiers présents.
shopt -s nullglob
series_list=()
for d in "$DIR_BARTENDER"/*/; do
  s="$(basename "$d")"
  is_non_series "$s" && continue
  [[ "$s" =~ ^(.+)_(D[0-9]+)$ ]] || { log "  ignoré, nom hors format : $s" | tee -a "$LOG"; continue; }
  series_list+=("${BASH_REMATCH[1]}")
done

IFS=$'\n' series_list=($(printf '%s\n' "${series_list[@]}" | sort -u)); unset IFS
(( ${#series_list[@]} > 0 )) || { err "aucune série dans $DIR_BARTENDER"; exit 1; }

log "${#series_list[@]} séries, points T0 ${TIMEPOINTS[*]}" | tee -a "$LOG"

# Passe 1 : complétude. Une série à laquelle il manque un point produirait
# moins de colonnes que les autres sans que rien ne le signale en aval.
incomplete=()
to_run=()

for serie in "${series_list[@]}"; do
  for species in ecoli salmonella; do
    t0="$(t0_sample_for "$species")"
    missing=()

    [[ -s "$(cluster_file "$t0" "$species")" ]] || missing+=("T0:cluster")
    [[ -s "$(quality_file "$t0" "$species")" ]] || missing+=("T0:quality")

    n_present=0
    for tp in "${TIMEPOINTS[@]}"; do
      cf="$(cluster_file "${serie}_${tp}" "$species")"
      qf="$(quality_file "${serie}_${tp}" "$species")"
      if [[ -s "$cf" && -s "$qf" ]]; then
        n_present=$((n_present + 1))
      else
        [[ -s "$cf" ]] || missing+=("${tp}:cluster")
        [[ -s "$qf" ]] || missing+=("${tp}:quality")
      fi
    done

    if (( n_present == 0 )); then
      echo -e "${serie}\t${species}\t0\t0\tespece_absente" >> "$SUMMARY"
    elif (( ${#missing[@]} > 0 )); then
      incomplete+=("$serie / $species : manque ${missing[*]}")
    else
      to_run+=("${serie}|${species}")
    fi
  done
done

if (( ${#incomplete[@]} > 0 )); then
  err "${#incomplete[@]} série(s) incomplète(s), rien n'a été écrit :"
  printf '  %s\n' "${incomplete[@]}" | tee -a "$LOG" >&2
  exit 1
fi

log "${#to_run[@]} séries à combiner" | tee -a "$LOG"
echo | tee -a "$LOG"

# Passe 2 : combinaison.
n_ok=0
n_fail=0
n_skip=0

for entry in "${to_run[@]}"; do
  serie="${entry%%|*}"
  species="${entry##*|}"

  out_dir="$DIR_COMBINED/$serie"
  mkdir -p "$out_dir"
  out_prefix="$out_dir/${serie}__${species}_combined"

  if [[ -s "${out_prefix}_cluster.csv" && "$FORCE" == "false" ]]; then
    log "  [$serie / $species] déjà fait" | tee -a "$LOG"
    n_skip=$((n_skip + 1))
    continue
  fi

  # Le combiner attend deux fichiers par point temporel, en alternance :
  # cluster_1, quality_1, cluster_2, quality_2, ... T0 en premier.
  t0="$(t0_sample_for "$species")"
  files=("$(cluster_file "$t0" "$species")" "$(quality_file "$t0" "$species")")
  labels=("T0")

  for tp in "${TIMEPOINTS[@]}"; do
    files+=("$(cluster_file "${serie}_${tp}" "$species")"
            "$(quality_file "${serie}_${tp}" "$species")")
    labels+=("$tp")
  done

  n_points=${#labels[@]}

  for i in "${!labels[@]}"; do
    echo -e "${serie}\t${species}\t$((i + 1))\t${labels[$i]}\t${files[$((i * 2))]}\t${files[$((i * 2 + 1))]}" >> "$MANIFEST"
  done

  joined="$(IFS=,; echo "${files[*]}")"
  clog="$DIR_LOGS/combiner_${serie}__${species}.log"

  log "  [$serie / $species] $n_points points" | tee -a "$LOG"

  if bartender_combiner_com -f "$joined" -o "$out_prefix" -c "$COMBINER_CUTOFF" \
       > "$clog" 2>&1; then

    if [[ -s "${out_prefix}_cluster.csv" ]]; then
      n_lin=$(( $(wc -l < "${out_prefix}_cluster.csv") - 1 ))
      n_tp=$(head -n 1 "${out_prefix}_cluster.csv" | tr ',' '\n' | grep -c '^time_point_' || true)

      if (( n_tp != n_points )); then
        err "    $n_tp colonnes temporelles, $n_points attendues"
        echo -e "${serie}\t${species}\t${n_tp}\t${n_lin}\tcolonnes_incoherentes" >> "$SUMMARY"
        n_fail=$((n_fail + 1))
        continue
      fi

      log "    $n_lin lignées, $n_tp points" | tee -a "$LOG"
      echo -e "${serie}\t${species}\t${n_tp}\t${n_lin}\tok" >> "$SUMMARY"
      n_ok=$((n_ok + 1))
    else
      err "    sortie manquante malgré un code de retour nul (voir $clog)"
      echo -e "${serie}\t${species}\t0\t0\tsortie_manquante" >> "$SUMMARY"
      n_fail=$((n_fail + 1))
    fi
  else
    err "    échec du combiner (voir $clog)"
    sed -n '1,5p' "$clog" | sed 's/^/      /' >&2 || true
    echo -e "${serie}\t${species}\t0\t0\techec" >> "$SUMMARY"
    n_fail=$((n_fail + 1))
  fi
done

banner "04 terminé"
log "  combinés  : $n_ok"
log "  sautés    : $n_skip"
log "  échecs    : $n_fail"
log "  sortie    : $DIR_COMBINED"
log "  manifeste : $MANIFEST"

(( n_fail == 0 )) || { err "$n_fail échec(s)"; exit 1; }
