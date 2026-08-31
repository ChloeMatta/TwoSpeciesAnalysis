# Limites de détection et effet des filtres de persistance.

if (!exists("IMPORT")) {
  chemin <- file.path(DIR_INTERIM, "01_import.rds")
  if (file.exists(chemin)) IMPORT <- readRDS(chemin) else
    stop("Charger d'abord 1_intersection/1_importReshape.R")
}

log_start("0_qc_1_detection")

# --- limites de détection ---

limitesDetection <- function(import = IMPORT) {
  res <- list()
  for (cle in names(import$brut)) {
    long   <- import$brut[[cle]]
    serie  <- sub("__.*$", "", cle)
    espece <- sub("^.*__", "", cle)

    for (tt in sort(unique(long$Time))) {
      v <- long$Reads[long$Time == tt]
      profondeur <- sum(v)
      nz <- v[v > 0]

      res[[length(res) + 1]] <- data.frame(
        serie = serie, espece = espece, temps = tt,
        profondeur = profondeur,
        n_lignees_detectees = length(nz),
        compte_min_non_nul  = if (length(nz)) min(nz) else NA_integer_,
        seuil_theorique = 1 / profondeur,
        seuil_observe   = if (length(nz)) min(nz) / profondeur else NA_real_,
        lectures_au_seuil_doblin = DOBLIN_SEUIL_FREQ * profondeur,
        proba_manquee_au_seuil = exp(-DOBLIN_SEUIL_FREQ * profondeur),
        stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, res)
}

DETECTION <- limitesDetection()
log_msg("limites de détection calculées sur ", nrow(DETECTION), " échantillons")

marginaux <- DETECTION[DETECTION$lectures_au_seuil_doblin < 10, ]
if (nrow(marginaux) > 0) {
  log_msg("[ATTENTION] ", nrow(marginaux),
          " échantillon(s) où le seuil de Doblin donne moins de 10 lectures")
  for (i in seq_len(min(nrow(marginaux), 10))) {
    log_msg("   ", marginaux$serie[i], " / ", marginaux$espece[i],
            " t=", marginaux$temps[i], " : ",
            round(marginaux$lectures_au_seuil_doblin[i], 1), " lectures, ",
            "risque de non-détection ",
            round(100 * marginaux$proba_manquee_au_seuil[i], 1), " %")
  }
}

# --- combien de points par lignée ---

distributionPoints <- function(import = IMPORT) {
  res <- list()
  for (cle in names(import$brut)) {
    long   <- import$brut[[cle]]
    serie  <- sub("__.*$", "", cle)
    espece <- sub("^.*__", "", cle)
    n_tot  <- length(unique(long$Time))

    n_points <- tapply(long$Reads, long$ID, function(v) sum(v > 0))
    tab <- table(factor(n_points, levels = 0:n_tot))

    res[[length(res) + 1]] <- data.frame(
      serie = serie, espece = espece,
      n_points_total = n_tot,
      n_points_detectee = as.integer(names(tab)),
      n_lignees = as.integer(tab),
      stringsAsFactors = FALSE)
  }
  out <- do.call(rbind, res)
  out[out$n_points_detectee > 0, ]
}

DISTRIB <- distributionPoints()

synth <- do.call(rbind, lapply(split(DISTRIB, list(DISTRIB$serie, DISTRIB$espece),
                                     drop = TRUE), function(d) {
  tot <- sum(d$n_lignees)
  data.frame(serie = d$serie[1], espece = d$espece[1],
             n_lignees = tot,
             pct_un_seul_point = 100 * sum(d$n_lignees[d$n_points_detectee == 1]) / tot,
             pct_tous_les_points = 100 * sum(
               d$n_lignees[d$n_points_detectee == d$n_points_total]) / tot,
             stringsAsFactors = FALSE)
}))
rownames(synth) <- NULL

log_msg("")
log_msg("PART DES LIGNÉES VUES À UN SEUL POINT")
for (esp in ESPECES) {
  s <- synth[synth$espece == esp, ]
  if (!nrow(s)) next
  log_msg("  ", esp, " : médiane ", round(median(s$pct_un_seul_point), 1),
          " %  (min ", round(min(s$pct_un_seul_point), 1),
          ", max ", round(max(s$pct_un_seul_point), 1), ")")
}

# --- effet des filtres de Doblin ---
effetFiltres <- function(import = IMPORT) {
  res <- list()
  for (cle in names(import$reshaped)) {
    tf     <- import$reshaped[[cle]]
    serie  <- sub("__.*$", "", cle)
    espece <- sub("^.*__", "", cle)

    fmax <- tapply(tf$value, tf$ID, max)
    npts <- tapply(tf$value, tf$ID, function(v) sum(v > 0))

    ok_freq <- fmax > DOBLIN_SEUIL_FREQ
    ok_pts  <- npts >= DOBLIN_MIN_POINTS

    res[[length(res) + 1]] <- data.frame(
      serie = serie, espece = espece,
      n_total = length(fmax),
      n_freq  = sum(ok_freq),
      n_points = sum(ok_pts),
      n_doblin = sum(ok_freq & ok_pts),
      pct_retenu = 100 * sum(ok_freq & ok_pts) / length(fmax),
      assez_pour_clustering = sum(ok_freq & ok_pts) >= 10 * DOBLIN_MIN_MEMBRES,
      stringsAsFactors = FALSE)
  }
  do.call(rbind, res)
}

FILTRES <- effetFiltres()

log_msg("")
log_msg("LIGNÉES ENTRANT DANS DOBLIN")
for (esp in ESPECES) {
  f <- FILTRES[FILTRES$espece == esp, ]
  if (!nrow(f)) next
  log_msg("  ", esp, " : médiane ", format(median(f$n_doblin), big.mark = " "),
          "  (min ", format(min(f$n_doblin), big.mark = " "),
          ", max ", format(max(f$n_doblin), big.mark = " "), ")")
}

insuffisants <- FILTRES[!FILTRES$assez_pour_clustering, ]
if (nrow(insuffisants) > 0) {
  log_msg("")
  log_msg("[ATTENTION] ", nrow(insuffisants),
          " série(s)/espèce(s) avec moins de ", 10 * DOBLIN_MIN_MEMBRES,
          " lignées après filtrage :")
  for (i in seq_len(nrow(insuffisants))) {
    log_msg("   ", insuffisants$serie[i], " / ", insuffisants$espece[i],
            " : ", insuffisants$n_doblin[i], " lignées")
  }
}

# --- figures ---
p1 <- ggplot(DETECTION, aes(x = factor(temps), y = seuil_observe,
                            colour = espece, group = interaction(serie, espece))) +
  geom_line(alpha = 0.4) +
  geom_point(size = 1.6) +
  geom_hline(yintercept = DOBLIN_SEUIL_FREQ, linetype = "dashed") +
  annotate("text", x = 1, y = DOBLIN_SEUIL_FREQ * 1.4,
           label = "seuil de Doblin", hjust = 0, size = 3) +
  scale_y_log10() +
  scale_colour_manual(values = especes.colors, labels = ESPECES_LABELS) +
  labs(x = "point temporel (jour)", y = "limite de détection observée",
       colour = NULL,
       title = "Limite de détection par échantillon",
       subtitle = paste("Une lignée sous cette fréquence est invisible.",
                        "Le seuil de Doblin doit rester au-dessus.")) +
  theme_Publication(base_size = 11, aspect.ratio = 0.6)

ggsave(file.path(DIR_FIGURES, "qc_limites_detection.pdf"), p1,
       width = 9, height = 6)

p2 <- ggplot(DISTRIB, aes(x = factor(n_points_detectee), y = n_lignees,
                          fill = espece)) +
  geom_col(position = "dodge") +
  facet_wrap(~ serie, scales = "free_y") +
  scale_fill_manual(values = especes.colors, labels = ESPECES_LABELS) +
  labs(x = "nombre de points où la lignée est détectée",
       y = "nombre de lignées", fill = NULL,
       title = "Persistance apparente des lignées",
       subtitle = paste("Un pic à 1 peut refléter du franchissement de seuil",
                        "de détection plutôt qu'un renouvellement réel.")) +
  theme_Publication(base_size = 9, aspect.ratio = 0.7)

ggsave(file.path(DIR_FIGURES, "qc_distribution_points.pdf"), p2,
       width = 14, height = 10)

# --- sauvegarde ---
write.csv(DETECTION, file.path(DIR_TABLES, "qc_limites_detection.csv"),
          row.names = FALSE)
write.csv(DISTRIB,   file.path(DIR_TABLES, "qc_distribution_points.csv"),
          row.names = FALSE)
write.csv(synth,     file.path(DIR_TABLES, "qc_persistance_synthese.csv"),
          row.names = FALSE)
write.csv(FILTRES,   file.path(DIR_TABLES, "qc_filtres_doblin.csv"),
          row.names = FALSE)

saveRDS(list(detection = DETECTION, distribution = DISTRIB,
             synthese = synth, filtres = FILTRES),
        file.path(DIR_INTERIM, "qc_detection.rds"))

log_msg("")
log_msg("écrit : ", file.path(DIR_TABLES, "qc_filtres_doblin.csv"))
log_end()
