# Lignées dominantes de chaque échantillon et recouvrements entre séries.
# Adapté de L. Gauthier, 1_intersection/2_calculateIntersection.R.

if (!exists("IMPORT")) {
  stop("Charger d'abord 0_config/0_config.R puis 1_intersection/1_importReshape.R")
}

log_start("2_calculateIntersection")

n_intersect <- N_INTERSECT
if (!exists("CRITERE_INTERSECT")) CRITERE_INTERSECT <- "max_post"
stopifnot(CRITERE_INTERSECT %in% c("max", "final", "max_post"))

if (!exists("SEUIL_MIN_POINTS_POST")) SEUIL_MIN_POINTS_POST <- 4

log_msg("critère de rang : ", CRITERE_INTERSECT, "  |  taille : ",
        format(n_intersect, big.mark = " "))
log_msg("ensemble seuil  : max > ", DOBLIN_SEUIL_FREQ,
        " et ", DOBLIN_MIN_POINTS, " points (avec T0)")
log_msg("ensemble post   : max_post > ", DOBLIN_SEUIL_FREQ,
        " et ", SEUIL_MIN_POINTS_POST, " points (hors T0)")

# --- attributs par lignée ---

attributsLignees <- function(tf) {

  d <- unique(tf[, 1:4])                      # ID, max, start, final

  post <- tf[tf$variable > 0, ]               # T0 est au jour 0

  mp <- tapply(post$value, post$ID, max)
  np <- tapply(tf$value,   tf$ID,   function(v) sum(v > 0))
  nq <- tapply(post$value, post$ID, function(v) sum(v > 0))

  d$max_post      <- as.numeric(mp[as.character(d$ID)])
  d$n_points      <- as.integer(np[as.character(d$ID)])
  d$n_points_post <- as.integer(nq[as.character(d$ID)])

  d$max_post[is.na(d$max_post)]           <- 0
  d$n_points_post[is.na(d$n_points_post)] <- 0

  d
}

# --- fetchTop ---

fetchTop <- function(reshaped_df, sample_cluster, n = n_intersect) {

  df.top <- attributsLignees(reshaped_df)

  n_eff <- min(n, nrow(df.top))

  classer <- function(cle) {
    sec <- switch(cle, max = "final", final = "max", max_post = "max")
    ordre <- order(-df.top[[cle]], -df.top[[sec]], as.character(df.top$ID))
    df.top[ordre[seq_len(n_eff)], ]
  }

  out <- lapply(c(final = "final", max = "max", max_post = "max_post"),
                function(cle) merge(classer(cle), sample_cluster, by = "ID"))

  assert(all(vapply(out, function(x) !any(is.na(x$Center)), logical(1))),
         "des lignées du top n'ont pas de séquence associée")

  out
}

# --- ensembles définis par seuil ---

ensembleSeuil <- function(reshaped_df, sample_cluster, exclure_t0 = FALSE) {
  d <- attributsLignees(reshaped_df)
  garde <- if (exclure_t0) {
    d$max_post > DOBLIN_SEUIL_FREQ & d$n_points_post >= SEUIL_MIN_POINTS_POST
  } else {
    d$max      > DOBLIN_SEUIL_FREQ & d$n_points      >= DOBLIN_MIN_POINTS
  }
  if (!any(garde)) return(character(0))
  unique(merge(d[garde, ], sample_cluster, by = "ID")$Center)
}

# --- table de correspondance entre séries ---

construireCorrespondance <- function(centres_list, especes = ESPECES) {
  out <- list()
  for (sp in especes) {
    cles <- grep(paste0("__", sp, "$"), names(centres_list), value = TRUE)
    if (length(cles) == 0) next
    acc <- NULL
    for (cle in cles) {
      serie <- sub(paste0("__", sp, "$"), "", cle)
      tmp <- centres_list[[cle]]
      names(tmp)[names(tmp) == "ID"] <- paste0(serie, ".ID")
      acc <- if (is.null(acc)) tmp else dplyr::full_join(acc, tmp, by = "Center")
    }
    cols_id <- setdiff(names(acc), "Center")
    acc$n_series <- rowSums(!is.na(acc[, cols_id, drop = FALSE]))
    out[[sp]] <- acc[order(-acc$n_series), ]
    log_msg("  ", sp, " : ", format(nrow(acc), big.mark = " "),
            " séquences distinctes sur ", length(cles), " séries")
  }
  out
}

# --- exécution ---
TOPS       <- list()
SEUIL_DOB  <- list()
SEUIL_POST <- list()

for (cle in names(IMPORT$reshaped)) {
  log_msg("  fetchTop ", cle)
  tf <- IMPORT$reshaped[[cle]]
  ce <- IMPORT$centres[[cle]]
  TOPS[[cle]]       <- fetchTop(tf, ce)
  SEUIL_DOB[[cle]]  <- ensembleSeuil(tf, ce, exclure_t0 = FALSE)
  SEUIL_POST[[cle]] <- ensembleSeuil(tf, ce, exclure_t0 = TRUE)
}

CORRESPONDANCE <- construireCorrespondance(IMPORT$centres)

# --- ensembles par condition ---

grouper <- function(extraire) {
  out <- list()
  for (sp in ESPECES) {
    for (comb in COMBINAISONS_VALIDES) {
      cles <- grep(paste0("^", comb, "_R[0-9]+__", sp, "$"),
                   names(TOPS), value = TRUE)
      if (length(cles) == 0) next
      lst <- lapply(cles, extraire)
      names(lst) <- sub(paste0("__", sp, "$"), "", cles)
      out[[paste(comb, sp, sep = "__")]] <- lst
    }
  }
  out
}

ENSEMBLES_RANG  <- grouper(function(k) unique(TOPS[[k]][[CRITERE_INTERSECT]]$Center))
ENSEMBLES_SEUIL <- grouper(function(k) SEUIL_DOB[[k]])
ENSEMBLES_POST  <- grouper(function(k) SEUIL_POST[[k]])

ENSEMBLES_MAX   <- grouper(function(k) unique(TOPS[[k]]$max$Center))
ENSEMBLES_FINAL <- grouper(function(k) unique(TOPS[[k]]$final$Center))
ENSEMBLES <- ENSEMBLES_RANG

# --- recouvrements chiffrés ---

recouvrements <- function(ens, etiquette) {
  res <- list()
  for (grp in names(ens)) {
    lst <- ens[[grp]]
    if (length(lst) < 2 || any(lengths(lst) == 0)) next
    for (p in utils::combn(names(lst), 2, simplify = FALSE)) {
      a <- lst[[p[1]]]; b <- lst[[p[2]]]
      inter <- length(intersect(a, b))
      res[[length(res) + 1]] <- data.frame(
        ensemble = etiquette, groupe = grp,
        serie_A = p[1], serie_B = p[2],
        n_A = length(a), n_B = length(b), n_commun = inter,
        jaccard = inter / length(union(a, b)),
        overlap = inter / min(length(a), length(b)),
        stringsAsFactors = FALSE)
    }
    commun <- Reduce(intersect, lst)
    res[[length(res) + 1]] <- data.frame(
      ensemble = etiquette, groupe = grp,
      serie_A = "TOUS", serie_B = "TOUS",
      n_A = NA, n_B = NA, n_commun = length(commun),
      jaccard = length(commun) / length(Reduce(union, lst)),
      overlap = length(commun) / min(lengths(lst)),
      stringsAsFactors = FALSE)
  }
  do.call(rbind, res)
}

RECOUVREMENTS <- rbind(
  recouvrements(ENSEMBLES_RANG,  paste0("rang_", CRITERE_INTERSECT)),
  recouvrements(ENSEMBLES_SEUIL, "seuil_doblin"),
  recouvrements(ENSEMBLES_POST,  "seuil_post"))

# --- sauvegarde ---
saveRDS(list(tops = TOPS, seuil_doblin = SEUIL_DOB, seuil_post = SEUIL_POST,
             correspondance = CORRESPONDANCE,
             ensembles = ENSEMBLES,
             ensembles_rang = ENSEMBLES_RANG,
             ensembles_seuil = ENSEMBLES_SEUIL,
             ensembles_post = ENSEMBLES_POST,
             ensembles_max = ENSEMBLES_MAX,
             ensembles_final = ENSEMBLES_FINAL,
             recouvrements = RECOUVREMENTS,
             critere = CRITERE_INTERSECT, n_intersect = n_intersect),
        file.path(DIR_INTERIM, "02_intersection.rds"))

write.csv(RECOUVREMENTS,
          file.path(DIR_TABLES, "02_recouvrements.csv"), row.names = FALSE)

for (sp in names(CORRESPONDANCE)) {
  write.csv(CORRESPONDANCE[[sp]],
            file.path(DIR_TABLES, paste0("02_correspondance_", sp, ".csv")),
            row.names = FALSE)
}

# --- résumé ---

log_msg("")
log_msg("échantillons traités : ", length(TOPS))

for (nom_ens in unique(RECOUVREMENTS$ensemble)) {
  log_msg("")
  log_msg("ENSEMBLE : ", nom_ens)
  for (esp in ESPECES) {
    d <- RECOUVREMENTS[RECOUVREMENTS$ensemble == nom_ens &
                         RECOUVREMENTS$serie_A != "TOUS" &
                         grepl(paste0("__", esp, "$"), RECOUVREMENTS$groupe), ]
    if (!nrow(d)) next
    log_msg("  ", sprintf("%-11s", esp),
            " taille médiane ", format(round(median(d$n_A)), big.mark = " "),
            "  |  Jaccard ", round(median(d$jaccard), 3),
            "  (", round(min(d$jaccard), 3), " – ",
            round(max(d$jaccard), 3), ")")
  }
}

log_msg("")
log_msg("SÉQUENCES DISTINCTES MOBILISÉES, toutes séries confondues")
for (nom_ens in c("seuil_doblin", "seuil_post")) {
  ens <- if (nom_ens == "seuil_doblin") ENSEMBLES_SEUIL else ENSEMBLES_POST
  for (esp in ESPECES) {
    cles <- grep(paste0("__", esp, "$"), names(ens), value = TRUE)
    if (!length(cles)) next
    tot <- length(unique(unlist(lapply(cles, function(k) unlist(ens[[k]])))))
    med <- median(unlist(lapply(cles, function(k) lengths(ens[[k]]))))
    log_msg("  ", sprintf("%-13s %-11s", nom_ens, esp),
            " ensemble médian ", format(round(med), big.mark = " "),
            "  |  total distinct ", format(tot, big.mark = " "),
            "  |  rapport ", round(tot / max(med, 1), 1))
  }
}
log_msg("  Un rapport proche de 1 signale que toutes les séries retiennent")
log_msg("  les mêmes lignées — donc un socle hérité, non une sélection.")

log_msg("")
log_msg("écrit : ", file.path(DIR_INTERIM, "02_intersection.rds"))
log_end()
