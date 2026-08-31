#!/usr/bin/env bash
set -euo pipefail

# Compte les deux identifiants d'espèce dans chaque FASTQ, run par run, avant
# toute fusion. Sert à savoir si une contamination apparente vient d'un seul
# run — auquel cas elle relève du démultiplexage ou de l'annotation — ou des
# deux, auquel cas elle est en amont du séquençage.
#
# La recherche est exacte, sans tolérance de mésappariement contrairement à
# 02_split_by_species.py : les valeurs absolues sont donc un peu plus basses,
# mais le critère est le même pour les deux runs et c'est leur comparaison qui
# est lue ici. Aucun fichier n'est modifié.

source "$(dirname "${BASH_SOURCE[0]}")/../config.sh"

usage() {
  cat <<'EOF'
Usage : especes_par_run.sh [options]

  --reads N       lectures examinées par fichier (défaut 400000)
  --all           fichiers entiers
  --filtre MOTIF  ne traiter que les échantillons dont le nom contient MOTIF
EOF
}

NREADS=400000
FILTRE=""

while (( $# > 0 )); do
  case "$1" in
    --reads)  NREADS="$2"; shift ;;
    --all)    NREADS=0 ;;
    --filtre) FILTRE="$2"; shift ;;
    -h|--help) usage; exit 0 ;;
    *) err "argument inconnu : $1"; usage >&2; exit 1 ;;
  esac
  shift
done

need_dir "$RUN1"
need_dir "$RUN2"
mkdir -p "$DIR_LOGS"

OUT="$DIR_LOGS/especes_par_run.tsv"
echo -e "echantillon\trun\tlectures\tecoli\tsalmonella\tambigu\tnon_attribue\tpct_ecoli\tpct_salmonella" > "$OUT"

# awk sort dès que MAX lectures sont lues ; gunzip reçoit alors un SIGPIPE et
# pipefail propagerait son code de retour non nul.
compter() {
  set +o pipefail
  gunzip -c "$1" 2>/dev/null | awk -v EC="$ECOLI_ID" -v SA="$SALMONELLA_ID" -v MAX="$NREADS" '
    NR % 4 == 2 {
      n++
      e = index($0, EC); s = index($0, SA)
      if      (e && !s) ec++
      else if (s && !e) sa++
      else if (e &&  s) am++
      else              un++
      if (MAX > 0 && n >= MAX) exit
    }
    END { printf "%d\t%d\t%d\t%d\t%d", n, ec+0, sa+0, am+0, un+0 }'
  set -o pipefail
}

trouver_fastq() {
  find "$1" -maxdepth 1 -name '*.fastq.gz' ! -name '*.md5' 2>/dev/null | head -n 1
}

shopt -s nullglob
echantillons=( "$RUN1"/Sample_* )
(( ${#echantillons[@]} > 0 )) || { err "aucun dossier Sample_* dans $RUN1"; exit 1; }

banner "Composition en espèces, run par run"
(( NREADS == 0 )) && log "fichiers entiers" || log "$NREADS premières lectures par fichier"
[[ -n "$FILTRE" ]] && log "filtre : $FILTRE"
echo

printf '%-18s %-6s %12s %10s %10s\n' "ECHANTILLON" "RUN" "LECTURES" "%ECOLI" "%SALM"

n_erreurs=0

for sample_dir in "${echantillons[@]}"; do
  sample_name="$(basename "$sample_dir")"
  simple="$(simplify_name "$sample_name")"

  [[ -n "$FILTRE" && "$simple" != *"$FILTRE"* ]] && continue

  for run_num in 1 2; do
    (( run_num == 1 )) && d="$sample_dir" || d="$RUN2/$sample_name"

    # Un fichier illisible ne doit pas interrompre les autres.
    if [[ ! -d "$d" ]] || ! fq="$(trouver_fastq "$d")" || [[ -z "$fq" ]] \
       || ! res="$(compter "$fq")"; then
      printf '%-18s %-6s %12s\n' "$simple" "run$run_num" "illisible"
      n_erreurs=$((n_erreurs + 1))
      continue
    fi

    IFS=$'\t' read -r n ec sa am un <<< "$res"

    if [[ -z "${n:-}" || "$n" == "0" ]]; then
      printf '%-18s %-6s %12s\n' "$simple" "run$run_num" "vide"
      n_erreurs=$((n_erreurs + 1))
      continue
    fi

    pe=$(awk -v a="$ec" -v b="$n" 'BEGIN { printf "%.3f", 100*a/b }')
    ps=$(awk -v a="$sa" -v b="$n" 'BEGIN { printf "%.3f", 100*a/b }')

    echo -e "${simple}\trun${run_num}\t${n}\t${ec}\t${sa}\t${am}\t${un}\t${pe}\t${ps}" >> "$OUT"
    printf '%-18s %-6s %12s %9s%% %9s%%\n' "$simple" "run$run_num" "$n" "$pe" "$ps"
  done
done

echo
banner "Écart entre les deux runs"

# Trié avant awk : trier sa sortie déplacerait l'en-tête au milieu du tableau.
tail -n +2 "$OUT" | sort -k1,1 | awk -F'\t' '
  {
    if ($2 == "run1") { e1[$1] = $8; ordre[++nk] = $1 }
    else              { e2[$1] = $8 }
  }
  END {
    if (nk == 0) { print "  aucune donnée"; exit }
    printf "%-18s %10s %10s %10s\n", "ECHANTILLON", "%EC run1", "%EC run2", "ECART"
    n = 0; nbig = 0
    for (i = 1; i <= nk; i++) {
      k = ordre[i]
      if (!(k in e1) || !(k in e2)) continue
      d = e1[k] - e2[k]
      # Le même ADN séquencé deux fois ne peut pas diverger de plus de
      # quelques points : au-delà, la cause est technique.
      if (d > 5 || d < -5) nbig++
      printf "%-18s %9s%% %9s%% %9.3f\n", k, e1[k], e2[k], d
      n++
    }
    printf "\n  %d échantillon(s), %d au-delà de 5 points d écart\n", n, nbig
  }'

echo
(( n_erreurs > 0 )) && log "fichiers illisibles : $n_erreurs"
log "tableau : $OUT"
