# Enchaîne les modules d'analyse dans une seule session R.
#
#   Rscript run_analysis.R [--list] [--from <module>] [modules...]

PROJECT_ROOT_FORCE <- Sys.getenv("TWOSPECIES_ROOT", unset = NA)

# --- mise en place ---
.dir_scripts <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)),
                         error = function(e) getwd())
if (!dir.exists(file.path(.dir_scripts, "0_config"))) .dir_scripts <- getwd()

if (!dir.exists(file.path(.dir_scripts, "0_config"))) {
  stop("0_config/ introuvable. Lancer depuis le dossier des scripts.")
}

if (!is.na(PROJECT_ROOT_FORCE)) {
  PROJECT_ROOT <- normalizePath(PROJECT_ROOT_FORCE, mustWork = FALSE)
} else {
  parent <- dirname(normalizePath(.dir_scripts))
  PROJECT_ROOT <- if (dir.exists(file.path(parent, "data", "combined"))) parent
                  else normalizePath(.dir_scripts)
}

setwd(.dir_scripts)

cat("=========================================================\n")
cat("PIPELINE D'ANALYSE\n")
cat("=========================================================\n")
cat("  scripts : ", .dir_scripts, "\n", sep = "")
cat("  racine  : ", PROJECT_ROOT, "\n", sep = "")

.combined <- file.path(PROJECT_ROOT, "data", "combined")
cat("  données : ", .combined,
    if (dir.exists(.combined)) "  [OK]" else "  [INTROUVABLE]", "\n", sep = "")

if (!dir.exists(.combined)) {
  cat("\nLe dossier data/combined n'existe pas sous cette racine.\n")
  cat("Définir TWOSPECIES_ROOT sur la racine du projet.\n")
  cat("Le chercher avec :  find ~ -type d -name combined 2>/dev/null\n")
  stop("données introuvables", call. = FALSE)
}
cat("\n")

# --- modules ---
MODULES <- list(
  config   = "0_config/0_config.R",
  import   = "1_intersection/1_importReshape.R",
  qc       = "0_qc/1_qc_detection.R",
  qcsalm   = "0_qc/2_qc_salmonella.R",
  qcchoix  = "0_qc/4_qc_choix_n_intersect.R",
  inter    = "1_intersection/2_calculateIntersection.R",
  plotint  = "1_intersection/3_plotIntersection.R",
  qcraref  = "0_qc/3_qc_rarefaction_reproductibilite.R",
  couleurs = "0_config/0_barcode_colors.R",
  dynamics = "2_dynamics/1_plotDynamics.R",
  divcalc  = "3_diversity/1_calculateDiversity.R",
  divplot  = "3_diversity/2_plotDiversity.R"
)

.args <- commandArgs(trailingOnly = TRUE)

if ("--list" %in% .args) {
  cat("Modules, dans l'ordre d'exécution :\n\n")
  for (n in names(MODULES)) {
    f <- MODULES[[n]]
    cat(sprintf("  %-9s %-46s %s\n", n, f,
                if (file.exists(f)) "" else "  [FICHIER ABSENT]"))
  }
  quit(save = "no")
}

choisis <- names(MODULES)

if ("--from" %in% .args) {
  depart <- .args[which(.args == "--from") + 1]
  if (!depart %in% names(MODULES)) stop("module inconnu : ", depart)
  choisis <- names(MODULES)[which(names(MODULES) == depart):length(MODULES)]
  choisis <- unique(c("config", choisis))
} else {
  demandes <- .args[.args %in% names(MODULES)]
  if (length(demandes) > 0) choisis <- unique(c("config", demandes))
}

# --- exécution ---

t_debut <- Sys.time()
bilan <- list()
prechargement_fait <- FALSE

precharger <- function() {

  f1 <- file.path(DIR_INTERIM, "01_import.rds")
  if (!"import" %in% choisis && !exists("IMPORT", envir = globalenv()) &&
      file.exists(f1)) {
    cat("  IMPORT rechargé depuis ", f1, "\n", sep = "")
    assign("IMPORT", readRDS(f1), envir = globalenv())
  }

  f2 <- file.path(DIR_INTERIM, "02_intersection.rds")
  if (!"inter" %in% choisis && file.exists(f2)) {
    cat("  objets d'intersection rechargés\n")
    .t <- readRDS(f2)

    correspondance <- c(
      TOPS            = "tops",
      ENSEMBLES       = "ensembles",
      ENSEMBLES_RANG  = "ensembles_rang",
      ENSEMBLES_SEUIL = "ensembles_seuil",
      ENSEMBLES_POST  = "ensembles_post",
      ENSEMBLES_MAX   = "ensembles_max",
      ENSEMBLES_FINAL = "ensembles_final",
      RECOUVREMENTS   = "recouvrements",
      CORRESPONDANCE  = "correspondance"
    )

    for (objet in names(correspondance)) {
      champ <- correspondance[[objet]]
      if (!is.null(.t[[champ]])) assign(objet, .t[[champ]], envir = globalenv())
    }
  }
  cat("\n")
}

for (nom in choisis) {

  f <- MODULES[[nom]]

  if (!file.exists(f)) {
    cat("---------------------------------------------------------\n")
    cat("MODULE ", nom, " : fichier absent (", f, ")\n", sep = "")
    cat("---------------------------------------------------------\n\n")
    bilan[[nom]] <- "absent"
    next
  }

  cat("---------------------------------------------------------\n")
  cat("MODULE ", nom, "  (", f, ")\n", sep = "")
  cat("---------------------------------------------------------\n")

  t0 <- Sys.time()
  ok <- tryCatch({ source(f, echo = FALSE); TRUE },
                 error = function(e) {
                   cat("\nERREUR : ", conditionMessage(e), "\n", sep = ""); FALSE })
  dt <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)

  if (!ok) {
    bilan[[nom]] <- "echec"
    cat("\nLa chaîne s'arrête ici : les modules suivants tourneraient sur\n")
    cat("des données incomplètes.\n\n")
    break
  }

  bilan[[nom]] <- paste0("ok (", dt, " s)")
  cat("  -> terminé en ", dt, " s\n\n", sep = "")

  if (nom == "config" && !prechargement_fait) {
    precharger()
    prechargement_fait <- TRUE
  }
}

# --- bilan ---
cat("=========================================================\n")
cat("BILAN\n")
cat("=========================================================\n")
for (n in names(bilan)) cat(sprintf("  %-9s %s\n", n, bilan[[n]]))
cat("  durée totale : ",
    round(as.numeric(difftime(Sys.time(), t_debut, units = "mins")), 1),
    " min\n", sep = "")

if (any(unlist(bilan) == "echec")) {
  cat("\n  Un module a échoué. Rien de ce qui suit n'a été produit.\n")
} else if (exists("DIR_TABLES")) {
  cat("\n  tableaux : ", DIR_TABLES, "\n", sep = "")
  cat("  figures  : ", DIR_FIGURES, "\n", sep = "")
  cat("  journaux : ", DIR_LOGS, "\n", sep = "")
}
cat("=========================================================\n")
