# TwoSpeciesAnalysis

Code d'analyse d'une expérience d'évolution sur un consortium de cross-feeding
obligatoire entre *Escherichia coli* ΔmetB et *Salmonella enterica*, suivi par
barcodage chromosomique sur dix passages successifs.

Le consortium a été propagé dans trois environnements nutritionnels modulant la
dépendance relative des partenaires, en monoculture et en coculture, avec trois
réplicats biologiques. Il n'y a pas de monoculture en lactose seul : c'est la
condition de dépendance obligatoire, où aucune des deux espèces ne survit
isolément. Cinq combinaisons de condition et de culture, trois réplicats
chacune, donnent quinze séries expérimentales, soit vingt-quatre séries
temporelles une fois les lectures séparées par espèce.

Sept points temporels ont été séquencés : T0, puis les passages 1, 2, 3, 6, 9
et 10. Les comparaisons entre échantillons portent sur le numéro de passage et
non sur le temps écoulé, l'intervalle entre passages différant selon la
condition à partir du sixième.

Deux étapes indépendantes : le prétraitement, du FASTQ brut aux tables de
lignées combinées, puis l'analyse à partir de ces tables.

## Structure

```
preprocessing/     bash + Python  — FASTQ  ->  data/combined/
analysis/          R              — data/combined/  ->  tables et figures
```

Le prétraitement a son propre README dans `preprocessing/`.

Les données brutes et les résultats ne sont pas versionnés. Les scripts
attendent la même racine de projet des deux côtés :

```
<racine>/
├── data/
│   ├── raw/          FASTQ des deux runs de séquençage
│   └── combined/     sortie du prétraitement, entrée de l'analyse
└── results/          tables, figures, journaux, objets intermédiaires
    └── figures/
    └── tables/
    └── logs/
    └── interim/

```

## Prétraitement

```bash
cd preprocessing
$EDITOR config.sh          # renseigner RUN1 et RUN2
./run_upstream.sh
```

Quatre étapes : fusion des deux runs de séquençage, séparation des lectures par
espèce d'après l'identifiant porté par la cassette de barcodage, extraction et
regroupement des barcodes avec Bartender, puis assemblage des séries
temporelles. Détail dans `preprocessing/README.md`.

## Analyse

```bash
cd analysis
export TWOSPECIES_ROOT=/chemin/vers/la/racine   # sinon détection automatique
Rscript run_analysis.R --list
Rscript run_analysis.R
```

Les modules partagent une session R : chacun consomme les objets du précédent,
et un échec arrête la chaîne. Pour relancer un module isolé après l'avoir
modifié, `Rscript run1.R 0_qc/2_qc_salmonella.R` recharge ce dont il a besoin.

| Dossier | Contenu |
|---|---|
| `0_config/` | paramètres, seuils, exclusions de contrôle qualité, palettes |
| `0_qc/` | limites de détection, origine des lignées, choix des seuils |
| `1_intersection/` | import, ancrage sur T0, lignées dominantes, recouvrements |
| `2_dynamics/` | trajectoires clonales, diagrammes de Muller |
| `3_diversity/` | nombres de Hill, raréfaction, filtres, goulot démographique |
| `4_doblin/` | regroupement des trajectoires par forme |
| `5_DCM/` | matrice de communauté et valeurs propres |
| `6_synthetic/` | communauté synthétique servant de modèle nul |
| `7_synthese/` | tableau des chiffres, de leur source et de leurs réserves |

## Trois choix méthodologiques

**Les comptes sont des lectures, pas des molécules dédupliquées.** L'UMI de
8 nucléotides n'offre que 65 536 combinaisons, et les lignées dominantes des
derniers points en occupent la quasi-totalité : leur nombre d'UMI mesure alors
le plafond du système d'identification plutôt que l'abondance. Les UMI restent
calculés comme mesure de contrôle qualité.

**Les séries se comparent sur les séquences, jamais sur les identifiants de
cluster.** Le regroupement est fait série par série : un même identifiant
désigne des lignées différentes d'une série à l'autre. Seule la séquence
consensus (colonne `Center`) traverse les échantillons.

**T0 est un échantillon unique partagé par toutes les séries.** Toute mesure
qui l'inclut mesure en partie ce socle commun, et le recouvrement entre
réplicats y vaut 100 % par construction. Les quantités sensibles sont donc
calculées en deux versions, avec et sans T0, et `1_intersection/1b_ancrage.R`
fournit la définition unique de l'ancrage sur la population fondatrice.

## Dépendances

Prétraitement : `python3` et les binaires
[Bartender](https://github.com/LaoZZZZZ/bartender-1.1) dans le `PATH`.

Analyse : R. `analysis/0_config/0_config.R` vérifie la présence des paquets au
chargement et s'arrête en donnant la commande d'installation s'il en manque —
`readr`, `dplyr`, `tidyr`, `reshape2`, `data.table`, `ggplot2`, `scales`,
`ggpubr`, `cowplot`, `entropy`, `grid`, `gridGraphics`, `ggnewscale`, `UpSetR`,
`dtwclust`, `dendextend`, `ggdendro`, `gplots`, `viridis`, `hash` et
`ggthemes`.

## Références

Les modules `4_doblin/` et `5_DCM/` portent des méthodes publiées :

- Zhao *et al.* (2018), Bartender.
- Serohijos *et al.* (2024), Doblin.
- Gencel, Gagné-Leroux & Serohijos (2025), *Bioinformatics*.
- Gencel *et al.* (2025), *Nature Communications*, Dynamic Covariance Mapping.

Plusieurs modules sont adaptés d'implémentations de Louis Gauthier et Melis
Gencel (laboratoire Serohijos, Université de Montréal).

## Contexte

Code du mémoire de maîtrise « Étude des dynamiques populationnelles
microbiennes : mécanismes génétiques et moléculaires qui sous-tendent
l'évolution d'un consortium écologique à deux espèces », Chloé Matta,
département de biochimie et médecine moléculaire, Université de Montréal, 2026.
