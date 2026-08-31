# E. coli reste-t-elle reproductible à la profondeur de S. enterica ?

if (!exists("IMPORT")) {
  chemin <- file.path(DIR_INTERIM, "01_import.rds")
  if (file.exists(chemin)) IMPORT <- readRDS(chemin) else
    stop("Charger d'abord 1_intersection/1_importReshape.R")
}

log_start("0_qc_3_rarefaction")

N_TIRAGES <- 5
N_NUL     <- 200

if (!exists("CRITERE_INTERSECT"))     CRITERE_INTERSECT <- "max_post"
if (!exists("SEUIL_MIN_POINTS_POST")) SEUIL_MIN_POINTS_POST <- 4

log_msg("critère : ", CRITERE_INTERSECT, "  |  taille : ",
        format(N_INTERSECT, big.mark = " "))

# --- appauvrissement ---

appauvrir <- function(x, cible) {
  total <- sum(x)
  if (total <= cible) return(x)
  as.integer(stats::rmultinom(1, size = cible, prob = x / total))
}

# --- profondeurs cibles ---
profondeurs <- function(import = IMPORT) {
  res <- list()
  for (cle in names(import$brut)) {
    long <- import$brut[[cle]]
    d <- tapply(long$Reads, long$Time, sum)
    res[[cle]] <- data.frame(serie = sub("__.*$", "", cle),
                             espece = sub("^.*__", "", cle),
                             temps = as.numeric(names(d)),
                             profondeur = as.numeric(d),
                             stringsAsFactors = FALSE)
  }
  do.call(rbind, res)
}

PROF <- profondeurs()
cibles <- PROF[PROF$espece == "salmonella", c("serie", "temps", "profondeur")]
names(cibles)[3] <- "cible"

cible_globale <- tapply(cibles$cible, cibles$temps, median)

cibleFor <- function(serie, temps) {
  v <- cibles$cible[cibles$serie == serie & cibles$temps == temps]
  if (length(v) == 1 && is.finite(v)) return(v)
  v <- cible_globale[as.character(temps)]
  if (length(v) == 1 && is.finite(v)) return(unname(v))
  NA_real_
}

log_msg("profondeurs cibles reprises de Salmonella, point par point")

# --- statistiques d'une série ---

statsSerie <- function(long, centres, n_top = N_INTERSECT,
                       critere = CRITERE_INTERSECT) {

  large <- reshape2::dcast(long, ID ~ Time, value.var = "Reads")
  m <- as.matrix(large[, -1]); m[is.na(m)] <- 0
  freq <- sweep(m, 2, colSums(m), `/`); freq[!is.finite(freq)] <- 0

  temps <- as.numeric(colnames(large)[-1])
  post  <- which(temps > 0)

  fmax  <- apply(freq, 1, max)
  final <- freq[, ncol(freq)]
  fpost <- if (length(post) > 1) apply(freq[, post, drop = FALSE], 1, max)
           else freq[, post]
  npts  <- rowSums(m > 0)
  npost <- rowSums(m[, post, drop = FALSE] > 0)

  g_dob  <- fmax  > DOBLIN_SEUIL_FREQ & npts  >= DOBLIN_MIN_POINTS
  g_post <- fpost > DOBLIN_SEUIL_FREQ & npost >= SEUIL_MIN_POINTS_POST

  principal  <- switch(critere, max = fmax,  final = final, max_post = fpost)
  secondaire <- switch(critere, max = final, final = fmax,  max_post = fmax)
  ordre <- order(-principal, -secondaire, as.character(large$ID))
  ids_top <- large$ID[ordre[seq_len(min(n_top, length(ordre)))]]

  corresp <- setNames(as.character(centres$Center), as.character(centres$ID))
  seq_of <- function(ids) {
    s <- unname(corresp[as.character(ids)])
    unique(s[!is.na(s)])
  }

  list(n_doblin    = sum(g_dob),
       n_post      = sum(g_post),
       n_detectees = length(seq_of(large$ID[rowSums(m) > 0])),
       top         = seq_of(ids_top),
       doblin      = seq_of(large$ID[g_dob]),
       post        = seq_of(large$ID[g_post]),
       detectees   = seq_of(large$ID[rowSums(m) > 0]))
}

# --- recouvrements et modèle nul ---
recouvrementsObs <- function(ens) {
  paires <- utils::combn(length(ens), 2, simplify = FALSE)
  jac <- vapply(paires, function(p)
    length(intersect(ens[[p[1]]], ens[[p[2]]])) /
      length(union(ens[[p[1]]], ens[[p[2]]])), numeric(1))
  list(jaccard = median(jac), triple = length(Reduce(intersect, ens)))
}

nulRecouvrement <- function(tailles, pool_seqs, n_rep = N_NUL) {
  P <- length(pool_seqs)
  if (length(tailles) < 2 || P < max(tailles)) return(c(NA, NA))
  j <- numeric(n_rep); tri <- numeric(n_rep)
  for (r in seq_len(n_rep)) {
    ens <- lapply(tailles, function(k) sample.int(P, k))
    paires <- utils::combn(length(ens), 2, simplify = FALSE)
    j[r] <- median(vapply(paires, function(p)
      length(intersect(ens[[p[1]]], ens[[p[2]]])) /
        length(union(ens[[p[1]]], ens[[p[2]]])), numeric(1)))
    tri[r] <- length(Reduce(intersect, ens))
  }
  c(median(j), median(tri))
}

JEUX <- c("top", "doblin", "post")

# --- exécution ---
resultats <- list()

for (comb in COMBINAISONS_VALIDES) {
  for (esp in ESPECES) {

    cles <- grep(paste0("^", comb, "_R[0-9]+__", esp, "$"),
                 names(IMPORT$brut), value = TRUE)
    if (length(cles) < 2) next

    # --- version complète -------------------------------------------------
    st <- lapply(cles, function(k) statsSerie(IMPORT$brut[[k]],
                                              IMPORT$centres[[k]]))
    pool <- unique(unlist(lapply(st, `[[`, "detectees")))

    for (jeu in JEUX) {
      ens <- lapply(st, `[[`, jeu)
      if (any(lengths(ens) < 2)) next
      obs <- recouvrementsObs(ens)
      nul <- nulRecouvrement(lengths(ens), pool)
      resultats[[length(resultats) + 1]] <- data.frame(
        condition = comb, espece = esp, version = "complète", ensemble = jeu,
        profondeur_mediane = median(PROF$profondeur[
          PROF$espece == esp & grepl(paste0("^", comb, "_R"), PROF$serie)]),
        taille_ens = median(lengths(ens)),
        jaccard = obs$jaccard, jaccard_nul = nul[1],
        rapport_jaccard = obs$jaccard / nul[1],
        intersection_triple = obs$triple,
        stringsAsFactors = FALSE)
    }

    # --- version appauvrie, E. coli seulement -----------------------------
    if (esp != "ecoli") next

    acc <- list()

    for (tirage in seq_len(N_TIRAGES)) {

      st_r <- lapply(cles, function(k) {
        long  <- IMPORT$brut[[k]]
        serie <- sub("__.*$", "", k)
        for (tt in unique(long$Time)) {
          c_tt <- cibleFor(serie, tt)
          if (is.finite(c_tt)) {
            idx <- long$Time == tt
            long$Reads[idx] <- appauvrir(long$Reads[idx], c_tt)
          }
        }
        statsSerie(long, IMPORT$centres[[k]])
      })

      pool_r <- unique(unlist(lapply(st_r, `[[`, "detectees")))

      for (jeu in JEUX) {
        ens <- lapply(st_r, `[[`, jeu)
        if (any(lengths(ens) < 2)) next
        obs <- recouvrementsObs(ens)
        nul <- nulRecouvrement(lengths(ens), pool_r)
        acc[[jeu]] <- rbind(acc[[jeu]], data.frame(
          jaccard = obs$jaccard, rapport = obs$jaccard / nul[1],
          triple = obs$triple, taille = median(lengths(ens))))
      }
    }

    prof_cible <- median(vapply(sort(unique(PROF$temps)),
                                function(tt) cibleFor(paste0(comb, "_R1"), tt),
                                numeric(1)), na.rm = TRUE)

    for (jeu in names(acc)) {
      a <- acc[[jeu]]
      resultats[[length(resultats) + 1]] <- data.frame(
        condition = comb, espece = "ecoli_appauvrie", version = "appauvrie",
        ensemble = jeu,
        profondeur_mediane = prof_cible,
        taille_ens = median(a$taille),
        jaccard = median(a$jaccard),
        jaccard_nul = median(a$jaccard) / median(a$rapport),
        rapport_jaccard = median(a$rapport),
        intersection_triple = median(a$triple),
        stringsAsFactors = FALSE)
    }

    if (!is.null(acc[["post"]])) {
      log_msg("  ", sprintf("%-9s", comb), " ensemble post — E. coli ",
              round(median(acc[["post"]]$jaccard), 3), " une fois appauvrie")
    }
  }
}

RAREF <- do.call(rbind, resultats)
write.csv(RAREF, file.path(DIR_TABLES, "qc_rarefaction_reproductibilite.csv"),
          row.names = FALSE)

# --- contrôle de cohérence ---
log_msg("")
log_msg("CONTRÔLE DE COHÉRENCE")

chemin_int <- file.path(DIR_INTERIM, "02_intersection.rds")
if (file.exists(chemin_int)) {
  .r <- readRDS(chemin_int)$recouvrements
  .r <- .r[.r$serie_A != "TOUS" & grepl("__ecoli$", .r$groupe), ]
  correspondance <- c(top = paste0("rang_", CRITERE_INTERSECT),
                      doblin = "seuil_doblin", post = "seuil_post")
  for (jeu in names(correspondance)) {
    ici <- RAREF$jaccard[RAREF$espece == "ecoli" & RAREF$ensemble == jeu]
    la  <- .r$jaccard[.r$ensemble == correspondance[[jeu]]]
    if (!length(ici) || !length(la)) next
    ecart <- abs(median(ici) - median(la))
    log_msg("  ", sprintf("%-8s", jeu), " ici ", round(median(ici), 4),
            " | 2_calculateInter. ", round(median(la), 4),
            if (ecart > 0.01) "   [DÉSACCORD]" else "   accord")
  }
} else {
  log_msg("  02_intersection.rds absent, comparaison impossible")
}

# --- verdict ---
log_msg("")
log_msg("=======================================================")
log_msg("RÉSULTAT  —  ensemble `post` (hors inoculum)")
log_msg("=======================================================")

for (v in c("ecoli", "ecoli_appauvrie", "salmonella")) {
  s <- RAREF[RAREF$espece == v & RAREF$ensemble == "post", ]
  if (!nrow(s)) next
  log_msg(sprintf("  %-18s prof. %9s | lignées %6s | Jaccard %.3f",
                  v,
                  format(round(median(s$profondeur_mediane, na.rm = TRUE)), big.mark = " "),
                  format(round(median(s$taille_ens)), big.mark = " "),
                  median(s$jaccard)))
}

log_msg("")
log_msg("  Pour comparaison, ensemble `doblin` (T0 compris) :")
for (v in c("ecoli", "salmonella")) {
  s <- RAREF[RAREF$espece == v & RAREF$ensemble == "doblin", ]
  if (!nrow(s)) next
  log_msg(sprintf("  %-18s lignées %6s | Jaccard %.3f", v,
                  format(round(median(s$taille_ens)), big.mark = " "),
                  median(s$jaccard)))
}

log_msg("")
log_msg("  L'écart entre les deux lignes d'une même espèce mesure ce que")
log_msg("  l'inoculum commun apportait au recouvrement.")

# --- figure ---
d <- RAREF[!is.na(RAREF$jaccard), ]
d$espece <- factor(d$espece,
                   levels = c("ecoli", "ecoli_appauvrie", "salmonella"),
                   labels = c("E. coli", "E. coli appauvrie", "S. enterica"))
d$ensemble <- factor(d$ensemble, levels = JEUX,
                     labels = c("rang", "seuil, T0 compris", "seuil, hors T0"))

p <- ggplot(d, aes(x = espece, y = jaccard, fill = espece)) +
  geom_boxplot(alpha = 0.5, outlier.shape = NA) +
  geom_jitter(width = 0.12, size = 2.5) +
  facet_wrap(~ ensemble) +
  ylim(0, 1) +
  scale_fill_manual(values = c("#045a8d", "#77b5fe", "#CB6015"), guide = "none") +
  labs(x = NULL, y = "indice de Jaccard entre réplicats",
       title = "Reproductibilité, à profondeur et à inoculum contrôlés",
       subtitle = paste("E. coli appauvrie est sous-échantillonnée à la",
                        "profondeur de S. enterica.")) +
  theme_Publication(base_size = 11, aspect.ratio = 0.9)

ggsave(file.path(DIR_FIGURES, "qc_rarefaction_reproductibilite.pdf"), p,
       width = 12, height = 6)

log_msg("")
log_msg("écrit : ", file.path(DIR_TABLES, "qc_rarefaction_reproductibilite.csv"))
log_end()
