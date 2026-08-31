# D'où viennent les lignées absentes de T0 ?

if (!exists("IMPORT")) {
  chemin <- file.path(DIR_INTERIM, "01_import.rds")
  if (file.exists(chemin)) IMPORT <- readRDS(chemin) else
    stop("Charger d'abord 1_intersection/1_importReshape.R")
}

log_start("0_qc_6_hors_inoculum")

# --- lignées présentes à T0, ou non ---

analyserSerie <- function(cle) {

  long <- IMPORT$brut[[cle]]
  ids_t0 <- unique(long$ID[long$Time == 0 & long$Reads > 0])

  res <- list()

  for (tt in sort(unique(long$Time))) {
    if (tt == 0) next
    d <- long[long$Time == tt & long$Reads > 0, ]
    if (!nrow(d)) next

    nouvelles <- !(d$ID %in% ids_t0)
    tot <- sum(d$Reads)

    comptes_nouv <- d$Reads[nouvelles]

    res[[length(res) + 1]] <- data.frame(
      serie  = sub("__.*$", "", cle),
      espece = sub("^.*__", "", cle),
      temps  = tt,
      n_detectees      = nrow(d),
      n_hors_inoculum  = sum(nouvelles),
      pct_hors_inoculum = 100 * sum(nouvelles) / nrow(d),
      pct_lectures_hors = 100 * sum(comptes_nouv) / tot,
      mediane_comptes_hors = if (length(comptes_nouv)) median(comptes_nouv) else NA_real_,
      max_comptes_hors     = if (length(comptes_nouv)) max(comptes_nouv) else NA_real_,
      pct_hors_a_1_lecture = if (length(comptes_nouv))
        100 * mean(comptes_nouv == 1) else NA_real_,
      n_hors_sup_100 = sum(comptes_nouv >= 100),
      stringsAsFactors = FALSE)
  }

  do.call(rbind, res)
}

HORS <- do.call(rbind, lapply(names(IMPORT$brut), analyserSerie))
rownames(HORS) <- NULL

write.csv(HORS, file.path(DIR_TABLES, "qc_lignees_hors_inoculum.csv"),
          row.names = FALSE)

# --- lecture ---
log_msg("")
log_msg("LIGNÉES ABSENTES DE T0 — médiane sur les séries d'une espèce")
log_msg(sprintf("  %-11s %-5s %10s %10s %11s %9s %11s", "espece", "jour",
                "% des lign.", "% lectures", "mediane cpt",
                "% a 1 lect", "n > 100 lect"))

for (esp in ESPECES) {
  for (tt in sort(unique(HORS$temps))) {
    s <- HORS[HORS$espece == esp & HORS$temps == tt, ]
    if (!nrow(s)) next
    log_msg(sprintf("  %-11s %-5s %9.1f%% %9.2f%% %11s %8.0f%% %11s",
                    esp, tt,
                    median(s$pct_hors_inoculum),
                    median(s$pct_lectures_hors),
                    format(round(median(s$mediane_comptes_hors)), big.mark = " "),
                    median(s$pct_hors_a_1_lecture),
                    format(round(median(s$n_hors_sup_100)), big.mark = " ")))
  }
  log_msg("")
}

# --- verdict ---
log_msg("VERDICT")

for (esp in ESPECES) {
  s <- HORS[HORS$espece == esp, ]
  if (!nrow(s)) next

  part_lect  <- median(s$pct_lectures_hors)
  part_singl <- median(s$pct_hors_a_1_lecture, na.rm = TRUE)
  n_grosses  <- median(s$n_hors_sup_100)

  log_msg("  ", ESPECES_LABELS[[esp]], " : les lignées absentes de T0 portent ",
          round(part_lect, 2), " % des lectures, ",
          round(part_singl), " % d'entre elles n'ont qu'une lecture, et ",
          round(n_grosses), " dépassent 100 lectures.")

  if (part_lect < 5 && part_singl > 60) {
    log_msg("    -> Explication B : ce sont des artefacts. Elles gonflent le")
    log_msg("       compte de lignées sans peser dans la population. Le q1")
    log_msg("       tardif est donc surestimé, et T0 ne sous-échantillonne pas.")
  } else if (part_lect > 20) {
    log_msg("    -> Explication A ou entrée extérieure : ces lignées portent une")
    log_msg("       part substantielle de la population. Vérifier si les mêmes")
    log_msg("       apparaissent dans des séries indépendantes.")
  } else {
    log_msg("    -> Situation intermédiaire. Regarder le détail par série.")
  }
  log_msg("")
}

# --- le troisième cas : les mêmes dans plusieurs séries ? ---

log_msg("LIGNÉES HORS INOCULUM PARTAGÉES ENTRE SÉRIES")
log_msg("  (au moins 100 lectures dans au moins une série)")

for (esp in ESPECES) {

  cles <- grep(paste0("__", esp, "$"), names(IMPORT$brut), value = TRUE)
  if (length(cles) < 2) next

  par_serie <- lapply(cles, function(k) {
    long <- IMPORT$brut[[k]]
    ce   <- IMPORT$centres[[k]]
    ids_t0 <- unique(long$ID[long$Time == 0 & long$Reads > 0])
    d <- long[long$Time > 0 & long$Reads >= 100 & !(long$ID %in% ids_t0), ]
    if (!nrow(d)) return(character(0))
    corresp <- setNames(as.character(ce$Center), as.character(ce$ID))
    unique(unname(corresp[as.character(d$ID)]))
  })
  names(par_serie) <- cles

  toutes <- table(unlist(par_serie))
  if (!length(toutes)) {
    log_msg("  ", sprintf("%-11s", esp), " aucune lignée hors inoculum au-dessus",
            " de 100 lectures.")
    next
  }

  log_msg("  ", sprintf("%-11s", esp), " ", length(toutes),
          " séquences distinctes, présentes dans ",
          round(median(as.integer(toutes)), 1), " série(s) en médiane ; ",
          sum(toutes >= 0.5 * length(cles)),
          " apparaissent dans au moins la moitié des séries.")
}

log_msg("")
log_msg("  Des lignées abondantes, absentes de T0 et communes à des séries")
log_msg("  indépendantes ne peuvent venir ni de l'inoculum ni du bruit.")

# --- figure ---
p <- ggplot(HORS, aes(x = temps, y = pct_lectures_hors,
                      colour = espece, group = interaction(serie, espece))) +
  geom_line(linewidth = 0.8, alpha = 0.85) +
  geom_point(size = 1.6) +
  scale_x_continuous(breaks = TIME_BREAKS, labels = TIME_LABELS) +
  scale_colour_manual(values = especes.colors, labels = ESPECES_LABELS,
                      name = NULL) +
  labs(x = "jour", y = "part des lectures portee par des lignees absentes de T0",
       title = "Que pesent les lignees qui n'etaient pas dans l'inoculum ?",
       subtitle = paste("Faible et constant : artefacts de sequencage.",
                        "Eleve ou croissant : quelque chose est entre,",
                        "ou T0 sous-echantillonne.")) +
  theme_Publication(base_size = 11, aspect.ratio = 0.7)

ggsave(file.path(DIR_FIGURES, "qc_lignees_hors_inoculum.pdf"), p,
       width = 9, height = 6)

log_msg("")
log_msg("figures : ", file.path(DIR_FIGURES, "qc_lignees_hors_inoculum.pdf"))
log_end()
