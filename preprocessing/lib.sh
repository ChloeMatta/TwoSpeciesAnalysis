#!/usr/bin/env bash
# Fonctions communes. Sourcé par config.sh.

log() { echo "[$(date '+%H:%M:%S')] $*"; }
err() { echo "[$(date '+%H:%M:%S')] erreur: $*" >&2; }

banner() {
  echo "--------------------------------------------------------------"
  echo "$*"
  echo "--------------------------------------------------------------"
}

need() {
  command -v "$1" >/dev/null 2>&1 || { err "$1 introuvable dans le PATH"; exit 1; }
}

need_dir() {
  [[ -d "$1" ]] || { err "dossier absent : $1"; exit 1; }
  [[ -n "$(ls -A "$1" 2>/dev/null)" ]] || { err "dossier vide : $1"; exit 1; }
}

# Copie horodatée de la configuration, pour que chaque exécution reste
# rattachable aux paramètres qui l'ont produite.
snapshot_config() {
  mkdir -p "$DIR_LOGS"
  cp "$PIPELINE_DIR/config.sh" "$DIR_LOGS/config_$(date '+%Y%m%d_%H%M%S').sh"
}

# Sample_M9__Lactose__Meth_CoCulture_Rep_1_Day_10 -> Met_Co_R1_D10
simplify_name() {
  local sample="$1"

  case "$sample" in
    *T0_E_Coli*)     echo "$T0_ECOLI";       return ;;
    *T0_Salmonella*) echo "$T0_SALMONELLA";  return ;;
    *KP_Barcode*)    echo "$LIB_SALMONELLA"; return ;;
    *PA_Barcode*)    echo "$LIB_ECOLI";      return ;;
  esac

  local prefix culture rep day

  # L'ordre compte : Meth et Acetate avant Lactose seul.
  if   [[ "$sample" == *"M9__Lactose__Meth_"*    ]]; then prefix="Met"
  elif [[ "$sample" == *"M9__Lactose__Acetate_"* ]]; then prefix="Ace"
  elif [[ "$sample" == *"M9__Lactose_"*          ]]; then prefix="Lac"
  else prefix="INCONNU"; fi

  if   [[ "$sample" == *"CoCulture"*   ]]; then culture="Co"
  elif [[ "$sample" == *"MonoCulture"* ]]; then culture="Mono"
  else culture="INCONNU"; fi

  [[ "$sample" =~ Rep_([0-9]+) ]] && rep="R${BASH_REMATCH[1]}" || rep="INCONNU"
  [[ "$sample" =~ Day_([0-9]+) ]] && day="D${BASH_REMATCH[1]}" || day="INCONNU"

  echo "${prefix}_${culture}_${rep}_${day}"
}
