# Paramètres partagés par tous les modules : chemins, plan expérimental,
# points temporels, seuils, palettes, thèmes et journalisation.
# Adapté de L. Gauthier et M. Gencel, 0_config/0_config.R.

if (!exists("PROJECT_ROOT")) {
  PROJECT_ROOT <- local({
    p <- tryCatch(normalizePath(getwd()), error = function(e) getwd())
    for (i in 1:5) {
      if (dir.exists(file.path(p, "0_config"))) {
        if (dir.exists(file.path(dirname(p), "data", "combined"))) return(dirname(p))
        return(p)
      }
      p <- dirname(p)
    }
    stop("Racine du projet introuvable. Lancer depuis le dossier des scripts.")
  })
}

DIR_DATA    <- file.path(PROJECT_ROOT, "data")
DIR_COMBINED<- file.path(DIR_DATA, "combined")
DIR_RESULTS <- file.path(PROJECT_ROOT, "results")
DIR_INTERIM <- file.path(DIR_RESULTS, "interim")
DIR_FIGURES <- file.path(DIR_RESULTS, "figures")
DIR_TABLES  <- file.path(DIR_RESULTS, "tables")
DIR_LOGS    <- file.path(DIR_RESULTS, "logs")

for (d in c(DIR_INTERIM, DIR_FIGURES, DIR_TABLES, DIR_LOGS)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

outdir <- paste0(DIR_FIGURES, "/")

# --- Packages ---
.packages_requis <- c(
  "readr", "dplyr", "tidyr", "reshape2", "data.table",
  "ggplot2", "scales", "ggpubr", "cowplot",
  "entropy", "grid", "gridGraphics", "ggnewscale",
  "UpSetR", "dtwclust", "dendextend", "ggdendro",
  "gplots", "viridis", "hash", "ggthemes"
)

.manquants <- .packages_requis[!sapply(.packages_requis, requireNamespace,
                                       quietly = TRUE)]
if (length(.manquants) > 0) {
  stop("Packages manquants : ", paste(.manquants, collapse = ", "),
       "\ninstall.packages(c(",
       paste0('"', .manquants, '"', collapse = ", "), "))")
}
suppressPackageStartupMessages(
  invisible(lapply(.packages_requis, library, character.only = TRUE)))

set.seed(20260811)

options(warn = 1)

# --- Plan expérimental ---
CONDITIONS <- c("Lac", "Ace", "Met")

CONDITION_LABELS <- c(
  Lac = "M9 + lactose",
  Ace = "M9 + lactose + acétate",
  Met = "M9 + lactose + méthionine"
)

CULTURES <- c("Co", "Mono")
ESPECES  <- c("ecoli", "salmonella")

ESPECES_LABELS <- c(ecoli = "E. coli", salmonella = "S. enterica")

COMBINAISONS_VALIDES <- c("Lac_Co", "Met_Co", "Ace_Co", "Met_Mono", "Ace_Mono")
REPLICATS <- c("R1", "R2", "R3")

ESPECE_ATTENDUE <- c(Met_Mono = "ecoli", Ace_Mono = "salmonella")

N_SERIES_ATTENDU   <- length(COMBINAISONS_VALIDES) * length(REPLICATS)  # 15
N_FICHIERS_ATTENDU <- 3 * 3 * 2 + 2 * 3                                # 24

# --- Points temporels ---
TIMEPOINTS <- c("T0", "D1", "D2", "D3", "D6", "D9", "D10")

TIMEPOINT_JOURS <- c(T0 = 0, D1 = 1, D2 = 2, D3 = 3, D6 = 6, D9 = 9, D10 = 10)

stopifnot(length(TIMEPOINTS) == length(TIMEPOINT_JOURS),
          all(TIMEPOINTS %in% names(TIMEPOINT_JOURS)))

# --- Axe des temps ---
TIME_AXIS <- "jours"
stopifnot(TIME_AXIS %in% c("jours", "index"))

TIME_BREAKS <- if (TIME_AXIS == "jours") unname(TIMEPOINT_JOURS) else seq_along(TIMEPOINTS)
TIME_LABELS <- TIMEPOINTS
TIME_LIMITS <- range(TIME_BREAKS)

# --- Contrôle qualité ---
# --- Comptage ---
COMPTAGE <- "lectures"

# --- Critère d'acceptation des monocultures ---
QC_SEUIL_MONOCULTURE <- 0.80

QC_EXCLUSIONS <- c("Ace_Mono_R1_D10", "Ace_Mono_R2_D10", "Ace_Mono_R3_D10")

# --- PROBLÈME OUVERT : espèce inattendue dans les monocultures ---
PROBLEME_OUVERT_MONOCULTURES <- TRUE

# --- Paramètres d'analyse ---
# --- Diversité ---
RAREFIER_Q0    <- TRUE
RAREFIER_Q1    <- FALSE
RAREFIER_QINF  <- FALSE
RAREFACTION_N  <- 100

# --- Intersections ---
CRITERE_INTERSECT <- "max_post"        # "max_post", "max" ou "final"

N_INTERSECT <- 10000

ENSEMBLE_PRINCIPAL <- "seuil_post"

SEUIL_MIN_POINTS_POST <- 4

# --- Doblin ---
DOBLIN_SEUIL_FREQ     <- 1e-5
DOBLIN_MIN_POINTS     <- 5
DOBLIN_DISTANCE       <- "pearson"   # "pearson" (sur log10) ou "dtw"
DOBLIN_LIAISON        <- "average"   # UPGMA
DOBLIN_MIN_MEMBRES    <- 8
DOBLIN_LOESS_SPAN     <- 0.4

# --- DCM ---
DCM_FENETRES          <- "expansives"
DCM_MATRICES          <- c("B", "J")
DCM_GARDER_TOUTES_VP  <- TRUE
DCM_BOOTSTRAP_N       <- 200

# --- Couleurs ---

condition.colors <- c(Lac = "#045a8d", Ace = "#552586", Met = "#CB6015")
culture.colors   <- c(Co = "#1D3F6E", Mono = "#97A69C")
especes.colors   <- c(ecoli = "#045a8d", salmonella = "#CB6015")

eigen.colors <- c('#9b2335','#0F4C81','#e15d44','#6667AB','#aebf9a','#c5a2e8','#e1bc44',
                  '#884c5e','#218EAE','#009B77','#fabebe','#008080','#e6beff','#9a6324',
                  '#C96115','#800000','#808000','#ffd8b1','#00756d',"#B0BA97","#E940E2",
                  "#69A1AD","#E447AD","#84F046","#ADEAA5","#E2ECBC","#BC31EB","#E29B3F",
                  "#904D7E","#C756D7","#B5DFE9","#D8537A","#DE898C","#60ABE4","#9CE2CA",
                  "#8A764C","#E582CF","#E7BBAC","#ABE36B")

cluster.colors <- c("#3cb44b","#4363d8","#e6194B","#e8ca00","#911eb4","#f58231","#22766dff",
                    "#42d4f4","#f032e6","#9A6324","#2F4C39","#1D3F6E","#94170f","#665679",
                    "#F17829","#97A69C","#606EA9","#A9606E","#A99060","#F8F1AE","#bcf60c",
                    "#fabebe","#008080","#e6beff","#9a6324","#fffac8","#003D18","#82a479",
                    "#c74b0e","#77b5fe","#ccff00")

# --- Thèmes ---

theme_Publication <- function(base_size = 14, base_family = "Helvetica",
                              aspect.ratio = 0.75) {
  (ggthemes::theme_foundation(base_size = base_size, base_family = base_family)
   + theme(plot.title = element_text(face = "bold", size = rel(1.2), hjust = 0.5),
           text = element_text(),
           panel.background = element_rect(colour = NA, fill = "#FCFCFC"),
           plot.background  = element_rect(colour = NA),
           panel.border = element_rect(fill = NA, colour = "black", linewidth = 1),
           axis.title   = element_text(size = rel(1)),
           axis.title.y = element_text(angle = 90, vjust = 2),
           axis.title.x = element_text(vjust = -0.2),
           axis.text = element_text(),
           axis.line = element_line(colour = "black"),
           axis.ticks = element_line(),
           panel.grid.major = element_blank(),
           panel.grid.minor = element_blank(),
           plot.margin = unit(c(10, 5, 5, 5), "mm"),
           aspect.ratio = aspect.ratio))
}

theme_Matrix <- function(base_size = 14, base_family = "Helvetica") {
  (ggthemes::theme_foundation(base_size = base_size, base_family = base_family)
   + theme(plot.title = element_text(size = rel(1.2), hjust = 0.5),
           panel.background = element_rect(colour = NA, fill = "#FCFCFC"),
           plot.background  = element_rect(colour = NA),
           panel.border = element_rect(fill = NA, colour = "black", linewidth = 1),
           axis.title.y = element_text(angle = 90, vjust = 2),
           axis.text.x  = element_text(angle = 45, hjust = 1),
           axis.line = element_line(colour = "black"),
           panel.grid.major = element_blank(),
           panel.grid.minor = element_blank(),
           plot.margin = unit(c(10, 5, 5, 5), "mm")))
}

# --- Méthodes globales ---
# --- reformatTime -> mapTime ------------------------------------------------

mapTime <- function(tp) {
  out <- if (TIME_AXIS == "jours") unname(TIMEPOINT_JOURS[tp]) else match(tp, TIMEPOINTS)
  if (any(is.na(out))) {
    stop("Point(s) temporel(s) inconnu(s) : ",
         paste(unique(tp[is.na(out)]), collapse = ", "),
         "\nAttendus : ", paste(TIMEPOINTS, collapse = ", "))
  }
  out
}

# --- reshapeDF ---

reshapeDF <- function(raw_df) {

  sample <- raw_df

  test <- reshape2::dcast(sample, ID ~ Time, value.var = 'Reads')
  m    <- as.matrix(test[, -1])
  mat  <- as.data.frame(sweep(m, 2, colSums(m, na.rm = TRUE), `/`))
  mat$ID <- test$ID
  mat[, "mean"] <- apply(mat[, -ncol(mat)], 1, mean, na.rm = TRUE)
  mat[, "max"]  <- apply(mat[, -c(ncol(mat), ncol(mat) - 1)], 1, max, na.rm = TRUE)
  mat$start <- mat[, 1]
  mat$final <- mat[, ncol(mat) - 4]

  df <- reshape2::melt(mat, id.vars = c('ID', 'max', 'start', 'final', 'mean'))
  df$variable <- as.numeric(levels(df$variable))[df$variable]

  df$ID <- as.factor(df$ID)

  if (any(is.na(df$value))) {
    df[is.na(df$value), ]$value <- 0
  }

  tf <- df[order(df$max), ]

  return(tf)
}

# --- grab_grob ---
grab_grob <- function() {
  grid.echo()
  grid.grab()
}

# --- Journalisation ---

.log_con <- NULL

log_start <- function(module) {
  f <- file.path(DIR_LOGS, paste0(module, "_",
                                  format(Sys.time(), "%Y%m%d_%H%M%S"), ".log"))
  .log_con <<- file(f, open = "wt")
  log_msg("=== ", module, " ===")
  log_msg("R ", getRversion(), " | ", Sys.info()[["sysname"]])
  log_msg("racine : ", PROJECT_ROOT)
  log_msg("axe des temps : ", TIME_AXIS)
  invisible(f)
}

log_msg <- function(...) {
  txt <- paste0("[", format(Sys.time(), "%H:%M:%S"), "] ", ...)
  cat(txt, "\n", sep = "")
  if (!is.null(.log_con)) writeLines(txt, .log_con)
}

log_end <- function() {
  log_msg("terminé")
  if (!is.null(.log_con)) { close(.log_con); .log_con <<- NULL }
}

assert <- function(condition, message) {
  if (!isTRUE(all(condition))) {
    if (!is.null(.log_con)) log_msg("ÉCHEC : ", message)
    stop(message, call. = FALSE)
  }
  invisible(TRUE)
}

message("0_config.R chargé | racine : ", PROJECT_ROOT,
        " | axe : ", TIME_AXIS,
        " | intersections : ", CRITERE_INTERSECT, " @ ",
        format(N_INTERSECT, big.mark = " "),
        " | ensemble principal : ", ENSEMBLE_PRINCIPAL)
