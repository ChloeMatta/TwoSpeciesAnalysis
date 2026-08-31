# Origine des barcodes qui apparaissent après T0.

if (!exists("IMPORT")) {
  chemin <- file.path(DIR_INTERIM, "01_import.rds")
  if (file.exists(chemin)) IMPORT <- readRDS(chemin) else
    stop("Charger d'abord 1_intersection/1_importReshape.R")
}

log_start("0_qc_7_origine_tardives")

if (!exists("SEUIL_SOURCE_ERREUR")) SEUIL_SOURCE_ERREUR <- 1e-3

if (!exists("SEUIL_COMPTE_EXAMEN")) SEUIL_COMPTE_EXAMEN <- 10

log_msg("seuil des sources : ", SEUIL_SOURCE_ERREUR,
        " | compte minimal examiné : ", SEUIL_COMPTE_EXAMEN)

# --- voisinage à une substitution ---

indexer <- function(seqs) {
  e <- new.env(hash = TRUE, parent = emptyenv())
  for (s in seqs) assign(s, TRUE, envir = e)
  e
}

aUnVoisin <- function(seq, index) {
  ch <- strsplit(seq, "")[[1]]
  for (pos in seq_along(ch)) {
    orig <- ch[pos]
    for (b in c("A", "C", "G", "T")) {
      if (b == orig) next
      ch[pos] <- b
      if (!is.null(mget(paste0(ch, collapse = ""), envir = index,
                        ifnotfound = list(NULL))[[1]])) {
        ch[pos] <- orig
        return(TRUE)
      }
    }
    ch[pos] <- orig
  }
  FALSE
}

# --- analyse d'un échantillon ---
analyser <- function(cle, tt) {

  long <- IMPORT$brut[[cle]]
  ce   <- IMPORT$centres[[cle]]
  corresp <- setNames(as.character(ce$Center), as.character(ce$ID))

  ids_t0 <- unique(long$ID[long$Time == 0 & long$Reads > 0])

  d <- long[long$Time == tt & long$Reads > 0, ]
  if (!nrow(d)) return(NULL)
  tot <- sum(d$Reads)
  d$freq <- d$Reads / tot
  d$Center <- unname(corresp[as.character(d$ID)])
  d <- d[!is.na(d$Center), ]

  sources <- unique(d$Center[d$freq > SEUIL_SOURCE_ERREUR])
  if (length(sources) < 1) return(NULL)
  index <- indexer(sources)

  a_tester <- d[d$Reads >= SEUIL_COMPTE_EXAMEN & !(d$Center %in% sources), ]
  if (!nrow(a_tester)) return(NULL)

  a_tester$hors_t0 <- !(a_tester$ID %in% ids_t0)

  a_tester$voisin <- vapply(a_tester$Center, aUnVoisin, logical(1),
                            index = index)

  g1 <- a_tester[a_tester$hors_t0, ]
  g2 <- a_tester[!a_tester$hors_t0, ]

  data.frame(
    serie  = sub("__.*$", "", cle),
    espece = sub("^.*__", "", cle),
    temps  = tt,
    n_sources = length(sources),
    n_hors_t0 = nrow(g1),
    n_dans_t0 = nrow(g2),
    pct_voisin_hors_t0 = if (nrow(g1)) 100 * mean(g1$voisin) else NA_real_,
    pct_voisin_dans_t0 = if (nrow(g2)) 100 * mean(g2$voisin) else NA_real_,
    pct_lectures_voisines = if (nrow(g1))
      100 * sum(g1$Reads[g1$voisin]) / sum(g1$Reads) else NA_real_,
    stringsAsFactors = FALSE)
}

# --- exécution ---

res <- list()

for (cle in names(IMPORT$brut)) {
  long <- IMPORT$brut[[cle]]
  for (tt in sort(unique(long$Time))) {
    if (tt == 0) next
    r <- analyser(cle, tt)
    if (!is.null(r)) res[[length(res) + 1]] <- r
  }
  log_msg("  ", cle, " analysé")
}

ORIGINE <- do.call(rbind, res)
rownames(ORIGINE) <- NULL

write.csv(ORIGINE, file.path(DIR_TABLES, "qc_origine_lignees_tardives.csv"),
          row.names = FALSE)

# --- lecture ---
log_msg("")
log_msg("BARCODES À UNE SUBSTITUTION D'UNE SÉQUENCE ABONDANTE")
log_msg("  Comparaison de deux groupes du MÊME échantillon, au même seuil")
log_msg("  de compte : ceux absents de T0, et ceux présents à T0.")
log_msg("")
log_msg(sprintf("  %-11s %-5s %12s %12s %14s", "espece", "jour",
                "hors T0", "dans T0", "% lectures"))

for (esp in ESPECES) {
  for (tt in sort(unique(ORIGINE$temps))) {
    s <- ORIGINE[ORIGINE$espece == esp & ORIGINE$temps == tt, ]
    if (!nrow(s)) next
    log_msg(sprintf("  %-11s %-5s %11.1f%% %11.1f%% %13.1f%%", esp, tt,
                    median(s$pct_voisin_hors_t0, na.rm = TRUE),
                    median(s$pct_voisin_dans_t0, na.rm = TRUE),
                    median(s$pct_lectures_voisines, na.rm = TRUE)))
  }
  log_msg("")
}

# --- verdict ---

log_msg("VERDICT, POINT PAR POINT")

for (esp in ESPECES) {
  for (tt in sort(unique(ORIGINE$temps))) {
    s <- ORIGINE[ORIGINE$espece == esp & ORIGINE$temps == tt, ]
    if (!nrow(s)) next
    a <- median(s$pct_voisin_hors_t0, na.rm = TRUE)
    b <- median(s$pct_voisin_dans_t0, na.rm = TRUE)
    if (!is.finite(a) || !is.finite(b)) next

    diag <- if (a > 3 * b && a > 30) {
      "erreurs de sequencage : nettement plus voisines que les vraies lignees"
    } else if (a < 1.5 * b) {
      "pas des erreurs : meme taux de voisinage que les vraies lignees"
    } else {
      "intermediaire"
    }
    log_msg("  ", sprintf("%-11s t=%-3s  %5.1f%% contre %5.1f%%  -> %s",
                          esp, tt, a, b, diag))
  }
}

log_msg("")
log_msg("  Le groupe 'dans T0' est le temoin : ce sont de vraies lignees,")
log_msg("  soumises au meme sequencage et au meme clustering. L'ecart entre")
log_msg("  les deux taux est ce qui compte, pas leur valeur absolue.")

# --- figure ---
long_fig <- rbind(
  data.frame(ORIGINE[, c("serie", "espece", "temps")],
             groupe = "absents de T0", pct = ORIGINE$pct_voisin_hors_t0),
  data.frame(ORIGINE[, c("serie", "espece", "temps")],
             groupe = "presents a T0", pct = ORIGINE$pct_voisin_dans_t0))
long_fig <- long_fig[is.finite(long_fig$pct), ]

p <- ggplot(long_fig, aes(x = factor(temps), y = pct, fill = groupe)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_point(position = position_jitterdodge(jitter.width = 0.1,
                                             dodge.width = 0.75),
             size = 1.2, alpha = 0.6) +
  facet_wrap(~ espece, labeller = labeller(espece = ESPECES_LABELS)) +
  scale_fill_manual(values = c("absents de T0" = "#D55E00",
                               "presents a T0" = "#0072B2"), name = NULL) +
  labs(x = "jour", y = "part a une substitution d'une sequence abondante (%)",
       title = "Les barcodes apparus apres T0 sont-ils des erreurs ?",
       subtitle = paste("Le groupe present a T0 sert de temoin : ce sont de",
                        "vraies lignees. Un ecart marque signe une erreur de",
                        "sequencage.")) +
  theme_Publication(base_size = 11, aspect.ratio = 0.75)

ggsave(file.path(DIR_FIGURES, "qc_origine_lignees_tardives.pdf"), p,
       width = 11, height = 6)

log_msg("")
log_msg("figures : ", file.path(DIR_FIGURES, "qc_origine_lignees_tardives.pdf"))
log_end()
