# Lance un module isolé, avec configuration et objets déjà calculés.
#
#   Rscript run1.R 0_qc/2_qc_salmonella.R

PROJECT_ROOT_FORCE <- Sys.getenv("TWOSPECIES_ROOT", unset = NA)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  cat("Usage : Rscript run1.R <chemin/du/module.R>\n\n")
  cat("Exemple :\n  Rscript run1.R 0_qc/1_qc_detection.R\n")
  quit(save = "no", status = 1)
}

# --- où sont les scripts ---
.dir_scripts <- getwd()
for (i in 1:4) {
  if (dir.exists(file.path(.dir_scripts, "0_config"))) break
  .dir_scripts <- dirname(.dir_scripts)
}
if (!dir.exists(file.path(.dir_scripts, "0_config"))) {
  stop("0_config/ introuvable. Lancer depuis le dossier des scripts ou l'un ",
       "de ses sous-dossiers.")
}
setwd(.dir_scripts)

# --- racine du projet ---
PROJECT_ROOT <- if (!is.na(PROJECT_ROOT_FORCE)) {
  normalizePath(PROJECT_ROOT_FORCE, mustWork = FALSE)
} else {
  parent <- dirname(normalizePath(.dir_scripts))
  if (dir.exists(file.path(parent, "data", "combined"))) parent else
    normalizePath(.dir_scripts)
}

# --- le module demandé ---
module <- args[1]

if (!file.exists(module)) {
  trouve <- list.files(".", pattern = paste0("^", basename(module), "$"),
                       recursive = TRUE, full.names = FALSE)
  if (length(trouve) == 1) {
    module <- trouve
  } else if (length(trouve) > 1) {
    cat("Plusieurs fichiers portent ce nom :\n")
    cat(paste0("  ", trouve, collapse = "\n"), "\n")
    stop("préciser le chemin", call. = FALSE)
  } else {
    stop("module introuvable : ", args[1], call. = FALSE)
  }
}

cat("=========================================================\n")
cat("  scripts : ", .dir_scripts, "\n", sep = "")
cat("  racine  : ", PROJECT_ROOT, "\n", sep = "")
cat("  module  : ", module, "\n", sep = "")
cat("=========================================================\n\n")

# --- configuration ---
suppressPackageStartupMessages(source("0_config/0_config.R"))

# --- objets déjà calculés ---

.rds <- file.path(DIR_INTERIM, "01_import.rds")
if (!exists("IMPORT") && file.exists(.rds)) {
  cat("  IMPORT rechargé depuis ", .rds, "\n", sep = "")
  IMPORT <- readRDS(.rds)
}

.rds2 <- file.path(DIR_INTERIM, "02_intersection.rds")
if (file.exists(.rds2)) {
  cat("  objets d'intersection rechargés\n")
  .tmp <- readRDS(.rds2)
  TOPS            <- .tmp$tops
  ENSEMBLES       <- .tmp$ensembles
  ENSEMBLES_MAX   <- .tmp$ensembles_max
  ENSEMBLES_FINAL <- .tmp$ensembles_final
  RECOUVREMENTS   <- .tmp$recouvrements
  CORRESPONDANCE  <- .tmp$correspondance
  rm(.tmp)
}
cat("\n")

# --- exécution ---
t0 <- Sys.time()
source(module, echo = FALSE)
cat("\n---------------------------------------------------------\n")
cat("terminé en ",
    round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1),
    " s\n", sep = "")
