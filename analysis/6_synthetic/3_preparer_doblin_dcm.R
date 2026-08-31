# Prépare Doblin et le DCM sur la communauté synthétique.

T_MODULE <- Sys.time()

if (!exists("log_msg"))   log_msg   <- function(...) cat(..., "\n", sep = "")
if (!exists("log_start")) log_start <- function(x) log_msg("\n=== ", x, " ===")

.dir <- function(nom, defaut) {
  if (exists(nom)) get(nom) else {
    dir.create(defaut, recursive = TRUE, showWarnings = FALSE); defaut
  }
}
D_TABLES  <- .dir("DIR_TABLES",  file.path("results", "tables"))
D_INTERIM <- .dir("DIR_INTERIM", file.path("results", "interim"))

S <- readRDS(file.path(D_INTERIM, "06_synthetique.rds"))
if (!exists("IMPORT")) IMPORT <- readRDS(file.path(D_INTERIM, "01_import.rds"))
CENTRES <- IMPORT$centres

# --- paramètres ---
N_PAR_CIBLE <- 1     # nombre de paires (reech, synth) retenues par cible
ESPECES     <- c("salmonella", "ecoli")

# --- sélection ---
log_start("6_synthetic_3 — préparation de Doblin et du DCM sur le synthétique")

cibles <- sort(unique(sub("^Reech_", "", sub("_[0-9]+__.*$", "",
                                             names(S$reel_reech)))))
log_msg(length(cibles), " cibles : ", paste(cibles, collapse = ", "))

serie_origine <- function(cle) {
  esp  <- sub("^.*__", "", cle)
  base <- sub("__.*$", "", cle)
  if (grepl("^Reech_", base))
    paste0("Lac_Co_", sub("^Reech_(R[0-9]+)_[0-9]+$", "\\1", base), "__", esp)
  else if (esp == "salmonella")
    paste0("Ace_Mono_", sub("^Synth_R[0-9]+_S(R[0-9]+)_E.*$", "\\1", base),
           "__salmonella")
  else
    paste0("Met_Mono_", sub("^Synth_R[0-9]+_S.*_E(R[0-9]+)$", "\\1", base),
           "__ecoli")
}

retenues <- character(0)
for (cb in cibles) {
  for (i in seq_len(N_PAR_CIBLE)) {
    for (esp in ESPECES) {
      k_r <- paste0("Reech_", cb, "_", i, "__", esp)
      k_s <- paste0("Synth_", cb, "_S", cb, "_E", cb, "__", esp)
      if (!is.null(S$reel_reech[[k_r]])) retenues <- c(retenues, k_r)
      if (!is.null(S$synth[[k_s]]))      retenues <- c(retenues, k_s)
    }
  }
}
retenues <- unique(retenues)

if (!length(retenues))
  stop("aucune serie retenue : verifier les noms dans 06_synthetique.rds")

# --- assemblage au format IMPORT ---
brut <- list(); centres <- list(); journal <- list()

for (k in retenues) {
  d <- if (!is.null(S$reel_reech[[k]])) S$reel_reech[[k]] else S$synth[[k]]
  orig <- serie_origine(k)
  if (is.null(CENTRES[[orig]]))
    stop("table de centres introuvable pour ", k, " (origine : ", orig, ")")

  brut[[k]]    <- d[, c("ID", "Time", "Reads")]
  centres[[k]] <- CENTRES[[orig]]

  journal[[length(journal) + 1L]] <- data.frame(
    serie = k, type = if (grepl("^Reech_", k)) "reel reechantillonne" else
                      "synthetique",
    espece = sub("^.*__", "", k), origine = orig,
    n_lignees = length(unique(d$ID)), n_points = length(unique(d$Time)),
    reads_total = sum(d$Reads), stringsAsFactors = FALSE)
}

J <- do.call(rbind, journal)
write.csv(J, file.path(D_TABLES, "synth_series_retenues.csv"), row.names = FALSE)

saveRDS(list(brut = brut, centres = centres,
             origine = "06_synthetique.rds", tps = S$tps),
        file.path(D_INTERIM, "01_import_synth.rds"))

log_msg("")
log_msg(length(brut), " séries assemblées")
log_msg(sprintf("   %-34s%-24s%-12s%14s", "serie", "type", "espece", "lignees"))
for (i in seq_len(nrow(J)))
  log_msg(sprintf("   %-34s%-24s%-12s%14s", J$serie[i], J$type[i], J$espece[i],
                  format(J$n_lignees[i], big.mark = " ")))

# --- contrôle avant lancement ---
log_msg("")
log_msg("CONTRÔLES")

ok_app <- TRUE
for (esp in ESPECES) {
  n_r <- sum(J$type == "reel reechantillonne" & J$espece == esp)
  n_s <- sum(J$type == "synthetique" & J$espece == esp)
  if (n_r != n_s) ok_app <- FALSE
  log_msg(sprintf("   (a) %-12s %d reechantillonnees / %d synthetiques  %s",
                  esp, n_r, n_s, if (n_r == n_s) "OK" else "DESEQUILIBRE"))
}

log_msg("   (b) profondeur par point, reech contre synth")
for (cb in cibles) for (esp in ESPECES) {
  kr <- paste0("Reech_", cb, "_1__", esp)
  ks <- paste0("Synth_", cb, "_S", cb, "_E", cb, "__", esp)
  if (is.null(brut[[kr]]) || is.null(brut[[ks]])) next
  pr <- vapply(S$tps, function(t) sum(brut[[kr]]$Reads[brut[[kr]]$Time == t]),
               numeric(1))
  ps <- vapply(S$tps, function(t) sum(brut[[ks]]$Reads[brut[[ks]]$Time == t]),
               numeric(1))
  log_msg(sprintf("       %-4s %-12s ecart max %.0f lecture(s)", cb, esp,
                  max(abs(pr - ps))))
}

log_msg("   (c) points temporels : ", paste0("D", S$tps, collapse = " "),
        "  (D10 absent, Ace_Mono y est exclu)")

# --- commandes à lancer ---
log_msg("")
log_msg("À LANCER ENSUITE — les modules existants, sans modification")
log_msg("")
log_msg("   cd <racine>/analysis")
log_msg("")
log_msg("   Rscript -e 'source(\"0_config/0_config.R\"); \\")
log_msg("     IMPORT <- readRDS(file.path(DIR_INTERIM, \"01_import_synth.rds\")); \\")
log_msg("     source(\"4_doblin/1_clustering_doblin.R\")'")
log_msg("")
log_msg("   Rscript -e 'source(\"0_config/0_config.R\"); \\")
log_msg("     IMPORT <- readRDS(file.path(DIR_INTERIM, \"01_import_synth.rds\")); \\")
log_msg("     source(\"4_doblin/3_coherence_clusters.R\")'")
log_msg("")
log_msg("   Rscript -e 'source(\"0_config/0_config.R\"); \\")
log_msg("     IMPORT <- readRDS(file.path(DIR_INTERIM, \"01_import_synth.rds\")); \\")
log_msg("     source(\"5_DCM/1_DCM_lineages.R\")'")
log_msg("")
log_msg("   Les noms de series etant distincts, les sorties s'ajoutent a")
log_msg("   celles du reel sans les ecraser. Les tableaux de bilan sont")
log_msg("   fusionnes, donc tu retrouveras reel et synthetique cote a cote")
log_msg("   dans doblin_seuils_proposes.csv, doblin_coherence.csv et")
log_msg("   dcm_bilan.csv — ce qui est exactement ce qu'il faut pour comparer.")
log_msg("")
log_msg("   ATTENTION : DOBLIN_SKIP_EXISTANT vaut TRUE dans 4_doblin/1, donc")
log_msg("   le reel ne sera pas recalcule. C'est voulu.")

if (exists("log_end")) {
  ok <- tryCatch({ log_end(T_MODULE); TRUE }, error = function(e) FALSE)
  if (!ok) tryCatch(log_end(), error = function(e)
    log_msg("terminé en ",
            round(difftime(Sys.time(), T_MODULE, units = "secs")), " s"))
} else {
  log_msg("terminé en ",
          round(difftime(Sys.time(), T_MODULE, units = "secs")), " s")
}
