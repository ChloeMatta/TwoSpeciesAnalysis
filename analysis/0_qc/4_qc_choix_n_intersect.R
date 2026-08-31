# Combien de lignées dominantes retenir, et classées selon quel critère ?

if (!exists("IMPORT")) {
  chemin <- file.path(DIR_INTERIM, "01_import.rds")
  if (file.exists(chemin)) IMPORT <- readRDS(chemin) else
    stop("Charger d'abord 1_intersection/1_importReshape.R")
}

log_start("0_qc_4_choix_n")

TAILLES <- c(500, 1000, 2000, 5000, 10000, 20000, 50000)

analyser <- function(valeurs, profondeur_ref, n) {
  n <- min(n, length(valeurs))
  tri <- sort(valeurs, decreasing = TRUE)
  seuil <- tri[n]
  n_dessus <- sum(valeurs > seuil)
  data.frame(
    n_demande = n,
    seuil = seuil,
    lectures_equivalentes = seuil * profondeur_ref,
    n_strictement_dessus = n_dessus,
    n_ex_aequo = sum(valeurs == seuil),
    places_a_pourvoir = n - n_dessus,
    pct_arbitraire = 100 * (n - n_dessus) / n,
    stringsAsFactors = FALSE)
}

res <- list()

for (cle in names(IMPORT$reshaped)) {

  d <- unique(IMPORT$reshaped[[cle]][, 1:4])    # ID, max, start, final

  long <- IMPORT$brut[[cle]]
  prof_par_point <- tapply(long$Reads, long$Time, sum)
  prof_dernier <- prof_par_point[length(prof_par_point)]
  prof_max     <- max(prof_par_point)

  for (crit in c("final", "max")) {
    ref <- if (crit == "final") prof_dernier else prof_max
    for (n in TAILLES) {
      if (n > nrow(d)) next
      r <- analyser(d[[crit]], ref, n)
      r$serie  <- sub("__.*$", "", cle)
      r$espece <- sub("^.*__", "", cle)
      r$critere <- crit
      r$n_lignees_total <- nrow(d)
      res[[length(res) + 1]] <- r
    }
  }
}

CHOIX <- do.call(rbind, res)
write.csv(CHOIX, file.path(DIR_TABLES, "qc_choix_n_intersect.csv"),
          row.names = FALSE)

# --- résumé ---
tableau <- function(colonne, format_cell) {
  for (esp in ESPECES) {
    log_msg("  ", esp)
    ligne <- sprintf("    %-8s", "N")
    for (n in TAILLES) ligne <- paste0(ligne, sprintf("%9s", format(n, big.mark = " ")))
    log_msg(ligne)
    for (crit in c("final", "max")) {
      ligne <- sprintf("    %-8s", crit)
      for (n in TAILLES) {
        s <- CHOIX[CHOIX$espece == esp & CHOIX$critere == crit &
                     CHOIX$n_demande == n, ]
        ligne <- paste0(ligne, if (nrow(s))
          format_cell(median(s[[colonne]])) else sprintf("%9s", "-"))
      }
      log_msg(ligne)
    }
    log_msg("")
  }
}

log_msg("")
log_msg("PART ARBITRAIRE DE L'ENSEMBLE, médiane sur les 15 séries")
log_msg("  (fraction des membres tirés parmi des ex aequo)")
log_msg("")
tableau("pct_arbitraire", function(v) sprintf("%8.0f%%", v))

log_msg("LECTURES ÉQUIVALENTES AU SEUIL, médiane")
log_msg("  (une valeur de 1 signifie qu'on sélectionne des lignées vues une")
log_msg("   seule fois — donc qu'on a dépassé ce que les données portent)")
log_msg("")
tableau("lectures_equivalentes", function(v) sprintf("%9.1f", v))

log_msg("PLUS GRANDE TAILLE ACCEPTABLE (part arbitraire < 5 %)")
log_msg("")
for (esp in ESPECES) {
  for (crit in c("final", "max")) {
    s <- CHOIX[CHOIX$espece == esp & CHOIX$critere == crit, ]
    if (!nrow(s)) next
    agg <- tapply(s$pct_arbitraire, s$n_demande, median)
    ok <- as.numeric(names(agg))[agg < 5]
    log_msg("  ", sprintf("%-11s %-6s : ", esp, crit),
            if (length(ok)) format(max(ok), big.mark = " ") else
              "aucune taille testée ne convient")
  }
}

# --- figure ---
agg <- aggregate(pct_arbitraire ~ espece + critere + n_demande,
                 data = CHOIX, FUN = median)

p <- ggplot(agg, aes(x = n_demande, y = pct_arbitraire,
                     colour = espece, linetype = critere)) +
  geom_line(linewidth = 1) + geom_point(size = 2.5) +
  geom_hline(yintercept = 5, linetype = "dotted") +
  annotate("text", x = 550, y = 7, label = "5 %", hjust = 0, size = 3) +
  geom_vline(xintercept = N_INTERSECT, colour = "grey50") +
  annotate("text", x = N_INTERSECT * 1.1, y = 90, label = "valeur retenue",
           hjust = 0, size = 3, colour = "grey40") +
  scale_x_log10(breaks = TAILLES, labels = format(TAILLES, big.mark = " ")) +
  scale_colour_manual(values = especes.colors, labels = ESPECES_LABELS) +
  labs(x = "nombre de lignées retenues", y = "part de l'ensemble tirée au sort (%)",
       colour = NULL, linetype = "critère",
       title = "Jusqu'où peut-on descendre dans le classement ?",
       subtitle = paste("Au-delà d'une certaine taille, les lignées retenues",
                        "sont à égalité et le choix devient arbitraire.")) +
  theme_Publication(base_size = 11, aspect.ratio = 0.65)

ggsave(file.path(DIR_FIGURES, "qc_choix_n_intersect.pdf"), p,
       width = 9, height = 6)

log_msg("")
log_msg("écrit : ", file.path(DIR_TABLES, "qc_choix_n_intersect.csv"))
log_end()
