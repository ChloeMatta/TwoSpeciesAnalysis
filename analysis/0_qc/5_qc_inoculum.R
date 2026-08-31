# Structure de l'inoculum partagé.

if (!exists("IMPORT")) {
  chemin <- file.path(DIR_INTERIM, "01_import.rds")
  if (file.exists(chemin)) IMPORT <- readRDS(chemin) else
    stop("Charger d'abord 1_intersection/1_importReshape.R")
}

log_start("0_qc_5_inoculum")

# --- les fréquences à T0 ---

frequencesT0 <- function(import = IMPORT) {

  out <- list()

  for (sp in ESPECES) {
    cles <- grep(paste0("__", sp, "$"), names(import$brut), value = TRUE)
    if (!length(cles)) next

    totaux <- vapply(cles, function(k) {
      long <- import$brut[[k]]
      sum(long$Reads[long$Time == 0])
    }, numeric(1))

    if (length(unique(round(totaux))) > 1) {
      log_msg("  [ATTENTION] ", sp,
              " : les totaux à T0 diffèrent entre séries — T0 ne serait pas",
              " partagé ?")
      log_msg("    ", paste(paste0(names(totaux), "=",
                                   format(round(totaux), big.mark = " ")),
                            collapse = " | "))
    }

    long <- import$brut[[cles[1]]]
    v <- long$Reads[long$Time == 0]
    v <- v[v > 0]
    out[[sp]] <- sort(v, decreasing = TRUE)
  }

  out
}

T0 <- frequencesT0()

# --- structure de la distribution ---
gini <- function(x) {
  x <- sort(x)
  n <- length(x)
  2 * sum(seq_len(n) * x) / (n * sum(x)) - (n + 1) / n
}

log_msg("")
log_msg("STRUCTURE DE L'INOCULUM")
log_msg(sprintf("  %-11s %9s %9s %9s %9s %9s %7s", "espece", "lignees",
                "q1", "top1 %", "top10 %", "top1% des", "Gini"))

resume <- list()

for (sp in names(T0)) {

  v <- T0[[sp]]
  p <- v / sum(v)
  n <- length(v)

  q1 <- exp(-sum(p * log(p)))
  top1     <- 100 * p[1]
  top10    <- 100 * sum(p[seq_len(min(10, n))])
  top1pct  <- 100 * sum(p[seq_len(max(1, round(0.01 * n)))])

  log_msg(sprintf("  %-11s %9s %9.0f %9.2f %9.1f %9.1f %7.3f",
                  sp, format(n, big.mark = " "), q1, top1, top10, top1pct,
                  gini(v)))

  resume[[sp]] <- data.frame(
    espece = sp, n_lignees = n, q1 = q1, profondeur = sum(v),
    pct_top1 = top1, pct_top10 = top10, pct_top1pct = top1pct,
    gini = gini(v),
    n_pour_moitie = which(cumsum(p) >= 0.5)[1],
    stringsAsFactors = FALSE)
}

RESUME_T0 <- do.call(rbind, resume)
write.csv(RESUME_T0, file.path(DIR_TABLES, "qc_inoculum_distribution.csv"),
          row.names = FALSE)

log_msg("")
log_msg("  n_pour_moitie = nombre de lignées portant la moitié des lectures")
for (sp in names(T0)) {
  log_msg("    ", sprintf("%-11s", sp),
          format(RESUME_T0$n_pour_moitie[RESUME_T0$espece == sp],
                 big.mark = " "),
          " lignées sur ",
          format(RESUME_T0$n_lignees[RESUME_T0$espece == sp], big.mark = " "))
}

# --- les dix premières lignées ---

log_msg("")
log_msg("LES DIX LIGNÉES LES PLUS ABONDANTES À T0")

for (sp in names(T0)) {

  cles <- grep(paste0("__", sp, "$"), names(IMPORT$brut), value = TRUE)
  long <- IMPORT$brut[[cles[1]]]
  ce   <- IMPORT$centres[[cles[1]]]

  t0 <- long[long$Time == 0 & long$Reads > 0, ]
  t0 <- t0[order(-t0$Reads), ]
  t0 <- t0[seq_len(min(10, nrow(t0))), ]

  corresp <- setNames(as.character(ce$Center), as.character(ce$ID))
  t0$Center <- unname(corresp[as.character(t0$ID)])
  tot <- sum(long$Reads[long$Time == 0])

  log_msg("  ", ESPECES_LABELS[[sp]])
  for (i in seq_len(nrow(t0))) {
    log_msg(sprintf("    %2d. %-22s %10s lectures  %6.2f %%", i,
                    substr(t0$Center[i], 1, 22),
                    format(t0$Reads[i], big.mark = " "),
                    100 * t0$Reads[i] / tot))
  }
}

# --- les bibliothèques plasmidiques ---

log_msg("")
log_msg("BIBLIOTHÈQUES PLASMIDIQUES — séquencées avant intégration")

libs <- c(ecoli = "PA_Barcode", salmonella = "KP_Barcode")
trouvees <- 0

for (sp in names(libs)) {
  motif <- paste0(libs[[sp]], ".*", sp, ".*cluster\\.csv$")
  f <- list.files(DIR_COMBINED, pattern = motif, recursive = TRUE,
                  full.names = TRUE, ignore.case = TRUE)
  if (!length(f)) {
    f <- list.files(dirname(DIR_COMBINED), pattern = motif, recursive = TRUE,
                    full.names = TRUE, ignore.case = TRUE)
  }
  if (!length(f)) {
    log_msg("  ", libs[[sp]], " : fichier introuvable sous ", DIR_COMBINED)
    next
  }

  raw <- readr::read_csv(f[1], show_col_types = FALSE, progress = FALSE)
  cols <- grep("^time_point_", names(raw), value = TRUE)
  v <- rowSums(raw[, cols, drop = FALSE])
  v <- v[v > 0]
  p <- v / sum(v)

  log_msg("  ", sprintf("%-11s %-12s %8s lignées | q1 = %6.0f | Gini = %.3f",
                        sp, libs[[sp]], format(length(v), big.mark = " "),
                        exp(-sum(p * log(p))), gini(v)))
  trouvees <- trouvees + 1
}

if (trouvees == 0) {
  log_msg("  Aucune bibliothèque trouvée. Elles n'ont pas été assemblées par")
  log_msg("  04_combine_timepoints.sh, qui écarte les échantillons hors série.")
  log_msg("  Les traiter demanderait de lancer le combiner dessus séparément.")
  log_msg("  C'est le test le plus décisif des trois : il dirait si le")
  log_msg("  déséquilibre existait déjà avant l'intégration chromosomique.")
}

# --- figure ---

lorenz <- do.call(rbind, lapply(names(T0), function(sp) {
  v <- sort(T0[[sp]])
  data.frame(espece = sp,
             part_lignees = seq_along(v) / length(v),
             part_lectures = cumsum(v) / sum(v),
             stringsAsFactors = FALSE)
}))

p1 <- ggplot(lorenz, aes(x = part_lignees, y = part_lectures, colour = espece)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey60") +
  geom_line(linewidth = 1.1) +
  scale_colour_manual(values = especes.colors, labels = ESPECES_LABELS,
                      name = NULL) +
  scale_x_continuous(labels = scales::percent) +
  scale_y_continuous(labels = scales::percent) +
  labs(x = "fraction cumulee des lignees (classees par abondance)",
       y = "fraction cumulee des lectures",
       title = "Structure de l'inoculum : courbe de Lorenz",
       subtitle = paste("La diagonale serait l'equite parfaite.",
                        "Plus la courbe s'en ecarte, plus quelques lignees",
                        "dominent.")) +
  theme_Publication(base_size = 11, aspect.ratio = 1)

rang <- do.call(rbind, lapply(names(T0), function(sp) {
  v <- T0[[sp]]
  data.frame(espece = sp, rang = seq_along(v), freq = v / sum(v),
             stringsAsFactors = FALSE)
}))

p2 <- ggplot(rang, aes(x = rang, y = freq, colour = espece)) +
  geom_line(linewidth = 0.9) +
  scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = especes.colors, labels = ESPECES_LABELS,
                      name = NULL) +
  labs(x = "rang de la lignee", y = "frequence a T0",
       title = "Rang-abondance de l'inoculum",
       subtitle = paste("Une librairie construite normalement donne une",
                        "courbe plate sur plusieurs decades.")) +
  theme_Publication(base_size = 11, aspect.ratio = 0.9)

fig <- ggpubr::ggarrange(p1, p2, ncol = 2, common.legend = TRUE,
                         legend = "bottom")
ggsave(file.path(DIR_FIGURES, "qc_inoculum.pdf"), fig,
       width = 13, height = 6)

# --- lecture ---
log_msg("")
log_msg("COMMENT LIRE")
log_msg("  Un Gini proche de 0,5 et un top 1 sous 1 % : librairie normale,")
log_msg("  le desequilibre de q1 vient d'ailleurs.")
log_msg("  Un Gini au-dela de 0,8 ou quelques lignees a plus de 5 % :")
log_msg("  l'inoculum est reellement concentre, et le reequilibrage observe")
log_msg("  ensuite chez S. enterica devient un resultat.")
log_msg("")
log_msg("figures : ", file.path(DIR_FIGURES, "qc_inoculum.pdf"))
log_end()
