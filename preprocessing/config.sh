#!/usr/bin/env bash
# Paramètres du prétraitement. Aucune valeur n'est codée en dur ailleurs.

PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_ROOT="$(cd "$PIPELINE_DIR/.." && pwd)"

# --- Données brutes ---
# Les deux runs de séquençage de la même librairie. À adapter.
RUN1="${PROJECT_ROOT}/data/raw/run1/fastq"
RUN2="${PROJECT_ROOT}/data/raw/run2/fastq"

# --- Sorties ---
DIR_MERGED="${PROJECT_ROOT}/data/01_merged"
DIR_SPLIT="${PROJECT_ROOT}/data/02_split"
DIR_BARTENDER="${PROJECT_ROOT}/data/03_bartender"
DIR_COMBINED="${PROJECT_ROOT}/data/combined"
DIR_LOGS="${PROJECT_ROOT}/results/logs/upstream"

# --- Identifiants d'espèce ---
# Séquences terminales de la cassette de barcodage, spécifiques à l'espèce.
ECOLI_ID="CTCACGAGTGTGATATCTCGG"
SALMONELLA_ID="CTCGACTATGCAGTATCTCGG"
SPECIES_MAX_MISMATCH=1

# --- Bartender : extraction ---
BARCODE_PATTERN="CTGC[10]ATGCT[10]CTC"
QUAL_ASCII=30            # sous ce seuil, la base devient N
EXTRACT_MISMATCH=2       # toléré dans les régions conservées
UMI_POS=0
UMI_LEN=8

# --- Bartender : clustering et combinaison ---
CLUSTER_D=3
THREADS=4
COMBINER_CUTOFF=1

# T0 est ajouté en tête par 04_combine_timepoints.sh : ne pas le lister ici.
# Cet ordre fixe la numérotation time_point_1..N des colonnes produites.
TIMEPOINTS=(D1 D2 D3 D6 D9 D10)

T0_ECOLI="T0_Ecoli"
T0_SALMONELLA="T0_Salmonella"

# Librairies plasmidiques séquencées avant intégration chromosomique.
# Le nommage d'origine est inversé par rapport aux espèces.
LIB_ECOLI="PA_Barcode"
LIB_SALMONELLA="KP_Barcode"

NON_SERIES_SAMPLES=("$T0_ECOLI" "$T0_SALMONELLA" "$LIB_ECOLI" "$LIB_SALMONELLA")

# --- Comptage ---
# Le clustering porte sur les lectures, pas sur les molécules dédupliquées :
# l'UMI de 8 nt n'offre que 65 536 combinaisons et les lignées dominantes des
# derniers points en atteignent 99,98 %, si bien que le nombre d'UMI y mesure
# le plafond du système d'identification plutôt que l'abondance. Les UMI sont
# tout de même calculés, comme mesure de contrôle qualité (voir umi_stats.py).
CLUSTER_ON="reads"
RUN_UMI_QC=true

KEEP_TEMP_FASTQ=false    # les FASTQ décompressés sont volumineux

source "$PIPELINE_DIR/lib.sh"
