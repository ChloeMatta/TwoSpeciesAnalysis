#!/usr/bin/env bash
set -euo pipefail

# Extraction des barcodes puis clustering Bartender, par échantillon et espèce.
#
#   data/02_split/<ech>/<ech>__<espece>.fastq.gz
#       -> data/03_bartender/<ech>/{01_extractor,02_cluster,03_umi_qc,logs}/
#
# Le clustering porte sur le fichier de barcodes non dédupliqué (CLUSTER_ON).
# Les statistiques UMI sont produites à part, comme contrôle qualité.

source "$(dirname "${BASH_SOURCE[0]}")/config.sh"

FORCE=false
[[ "${1:-}" == "--force" ]] && FORCE=true

banner "03 -- Extraction et clustering"
snapshot_config

need bartender_extractor_com
need bartender_single_com
need python3
need_dir "$DIR_SPLIT"

if [[ "$CLUSTER_ON" != "reads" ]]; then
  err "CLUSTER_ON='$CLUSTER_ON' non supporté ; seul \"reads\" est implémenté"
  exit 1
fi

mkdir -p "$DIR_BARTENDER" "$DIR_LOGS"

LOG="$DIR_LOGS/03_extract_and_cluster.log"
: > "$LOG"

SUMMARY="$DIR_BARTENDER/EXTRACT_CLUSTER_SUMMARY.tsv"
echo -e "echantillon\tespece\tn_lectures\tn_barcodes\ttaux_extraction\tn_clusters\tstatut" > "$SUMMARY"

log "motif $BARCODE_PATTERN, distance $CLUSTER_D" | tee -a "$LOG"
echo | tee -a "$LOG"

n_ok=0
n_fail=0
n_skip=0
shopt -s nullglob

for sample_dir in "$DIR_SPLIT"/*/; do
  sample="$(basename "$sample_dir")"

  out_dir="$DIR_BARTENDER/$sample"
  ext_dir="$out_dir/01_extractor"
  clu_dir="$out_dir/02_cluster"
  umi_dir="$out_dir/03_umi_qc"
  log_dir="$out_dir/logs"
  mkdir -p "$ext_dir" "$clu_dir" "$umi_dir" "$log_dir"

  echo "=== $sample ===" | tee -a "$LOG"

  for species in ecoli salmonella; do
    fq_gz="$sample_dir/${sample}__${species}.fastq.gz"

    if [[ ! -s "$fq_gz" ]]; then
      log "  [$species] FASTQ absent" | tee -a "$LOG"
      echo -e "${sample}\t${species}\t0\t0\tNA\t0\tabsent" >> "$SUMMARY"
      n_skip=$((n_skip + 1))
      continue
    fi

    prefix="${sample}__${species}"
    ext_prefix="$ext_dir/${prefix}_extracted"
    barcode_txt="${ext_prefix}_barcode.txt"
    clu_prefix="$clu_dir/${prefix}_cluster"

    if [[ -s "${clu_prefix}_cluster.csv" && "$FORCE" == "false" ]]; then
      n_clu=$(( $(wc -l < "${clu_prefix}_cluster.csv") - 1 ))
      log "  [$species] déjà fait ($n_clu clusters)" | tee -a "$LOG"
      echo -e "${sample}\t${species}\tNA\tNA\tNA\t${n_clu}\tdeja_fait" >> "$SUMMARY"
      n_ok=$((n_ok + 1))
      continue
    fi

    # bartender_extractor_com ne lit pas le gzip.
    fq_tmp="$sample_dir/${prefix}.tmp.fastq"
    gunzip -c "$fq_gz" > "$fq_tmp"
    n_reads=$(( $(wc -l < "$fq_tmp") / 4 ))

    # Un gzip vide pèse une vingtaine d'octets : -s ne suffit pas à le détecter.
    # C'est le cas normal d'une espèce absente d'une monoculture.
    if (( n_reads == 0 )); then
      log "  [$species] aucune lecture" | tee -a "$LOG"
      echo -e "${sample}\t${species}\t0\t0\tNA\t0\taucune_lecture" >> "$SUMMARY"
      rm -f "$fq_tmp"
      n_skip=$((n_skip + 1))
      continue
    fi

    log "  [$species] $n_reads lectures, extraction" | tee -a "$LOG"

    if ! bartender_extractor_com \
           -f "$fq_tmp" \
           -o "$ext_prefix" \
           -q "$QUAL_ASCII" \
           -p "$BARCODE_PATTERN" \
           -m "$EXTRACT_MISMATCH" \
           -u "${UMI_POS},${UMI_LEN}" \
           > "$log_dir/extractor_${species}.log" 2>&1; then
      err "  [$species] échec de l'extraction (voir $log_dir/extractor_${species}.log)"
      echo -e "${sample}\t${species}\t${n_reads}\t0\tNA\t0\techec_extraction" >> "$SUMMARY"
      [[ "$KEEP_TEMP_FASTQ" == "true" ]] || rm -f "$fq_tmp"
      n_fail=$((n_fail + 1))
      continue
    fi

    [[ "$KEEP_TEMP_FASTQ" == "true" ]] || rm -f "$fq_tmp"

    if [[ ! -s "$barcode_txt" ]]; then
      err "  [$species] aucun barcode extrait"
      echo -e "${sample}\t${species}\t${n_reads}\t0\t0\t0\taucun_barcode" >> "$SUMMARY"
      n_fail=$((n_fail + 1))
      continue
    fi

    n_bc=$(wc -l < "$barcode_txt" | tr -d ' ')
    taux=$(awk -v a="$n_bc" -v b="$n_reads" 'BEGIN { printf "%.4f", a/b }')
    log "    $n_bc barcodes (taux $taux)" | tee -a "$LOG"

    if [[ "$RUN_UMI_QC" == "true" ]]; then
      python3 "$PIPELINE_DIR/umi_stats.py" \
        "$barcode_txt" "$umi_dir/${prefix}" --umi-len "$UMI_LEN" \
        >> "$LOG" 2>&1 || log "    statistiques UMI en échec"
    fi

    log "    clustering" | tee -a "$LOG"

    if bartender_single_com \
         -f "$barcode_txt" \
         -o "$clu_prefix" \
         -d "$CLUSTER_D" \
         -t "$THREADS" \
         > "$log_dir/cluster_${species}.log" 2>&1; then

      # Le combiner attend les deux fichiers ; on vérifie les deux.
      if [[ -s "${clu_prefix}_cluster.csv" && -s "${clu_prefix}_barcode.csv" ]]; then
        n_clu=$(( $(wc -l < "${clu_prefix}_cluster.csv") - 1 ))
        log "    $n_clu clusters" | tee -a "$LOG"
        echo -e "${sample}\t${species}\t${n_reads}\t${n_bc}\t${taux}\t${n_clu}\tok" >> "$SUMMARY"
        n_ok=$((n_ok + 1))
      else
        err "    sorties manquantes malgré un code de retour nul"
        echo -e "${sample}\t${species}\t${n_reads}\t${n_bc}\t${taux}\t0\tsortie_manquante" >> "$SUMMARY"
        n_fail=$((n_fail + 1))
      fi
    else
      err "    échec du clustering (voir $log_dir/cluster_${species}.log)"
      echo -e "${sample}\t${species}\t${n_reads}\t${n_bc}\t${taux}\t0\techec_clustering" >> "$SUMMARY"
      n_fail=$((n_fail + 1))
    fi
  done
  echo | tee -a "$LOG"
done

banner "03 terminé"
log "  réussis : $n_ok"
log "  échecs  : $n_fail"
log "  sautés  : $n_skip"
log "  bilan   : $SUMMARY"

# Le combiner ne doit pas tourner sur un jeu incomplet : il produirait des
# séries tronquées sans le signaler.
(( n_fail == 0 )) || { err "$n_fail échec(s)"; exit 1; }
(( n_ok > 0 ))    || { err "aucun échantillon traité"; exit 1; }
