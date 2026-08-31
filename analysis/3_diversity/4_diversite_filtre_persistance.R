# Le gradient de diversité survit-il au filtre de persistance ?

T_MODULE <- Sys.time()

if (!exists("log_msg"))   log_msg   <- function(...) cat(..., "\n", sep = "")
if (!exists("log_start")) log_start <- function(x) log_msg("\n=== ", x, " ===")

.dir <- function(nom, defaut) {
  if (exists(nom)) get(nom) else {
    dir.create(defaut, recursive = TRUE, showWarnings = FALSE); defaut
  }
}
D_TABLES  <- .dir("DIR_TABLES",  file.path("results", "tables"))
D_FIGURES <- .dir("DIR_FIGURES", file.path("results", "figures"))
D_INTERIM <- .dir("DIR_INTERIM", file.path("results", "interim"))

if (!exists("IMPORT")) {
  chemin <- file.path(D_INTERIM, "01_import.rds")
  if (!file.exists(chemin))
    stop("IMPORT introuvable. Lancer d'abord 1_intersection/1_importReshape.R")
  IMPORT <- readRDS(chemin)
}
SERIES <- if (is.list(IMPORT) && !is.null(IMPORT$brut)) IMPORT$brut else IMPORT

SEUIL_PERSISTANCE  <- 2      # points temporels minimum pour retenir une lignée
SEUILS_SENSIBILITE <- c(1, 2, 3)   # 1 = aucun filtre, sert de référence

log_start("3_diversity_4 — diversité sous filtre de persistance")
log_msg(length(SERIES), " séries | seuil principal : ", SEUIL_PERSISTANCE,
        " points sur 7")

# --- nombres de Hill ---

calculate_q_0   <- function(p) sum(p > 0)
calculate_q_1   <- function(p) { p <- p[p > 0]; exp(-sum(p * log(p))) }
calculate_q_inf <- function(p) { p <- p[p > 0]; if (!length(p)) NA else 1 / max(p) }

rarefier_q0 <- function(x, n) {
  x <- x[x > 0]
  N <- sum(x)
  if (n >= N) return(length(x))
  sum(1 - exp(lchoose(round(N - x), round(n)) - lchoose(round(N), round(n))))
}

# --- application du filtre ---

.prepare <- function(d) {
  d$Time  <- as.numeric(as.character(d$Time))
  d$ID    <- as.character(d$ID)
  d$Reads <- as.numeric(d$Reads)
  d[d$Reads > 0, ]
}

cout <- list(); comp <- list()

for (cle in names(SERIES)) {

  d <- .prepare(SERIES[[cle]])
  if (!nrow(d)) next

  condition <- sub("_R[0-9]+$", "", sub("__.*$", "", cle))
  replicat  <- sub("^.*_(R[0-9]+)$", "\\1", sub("__.*$", "", cle))
  espece    <- sub("^.*__", "", cle)

  n_points <- table(d$ID)

  for (k in SEUILS_SENSIBILITE) {

    ids_ok <- names(n_points)[n_points >= k]
    dk <- d[d$ID %in% ids_ok, ]

    for (tt in sort(unique(d$Time))) {

      brut <- d[d$Time == tt, ]
      filt <- dk[dk$Time == tt, ]
      if (!nrow(brut)) next

      if (k == SEUIL_PERSISTANCE) {
        cout[[length(cout) + 1L]] <- data.frame(
          serie = sub("__.*$", "", cle), condition = condition,
          replicat = replicat, espece = espece, temps = tt,
          n_avant = nrow(brut), n_apres = nrow(filt),
          pct_lignees_retirees = 100 * (1 - nrow(filt) / nrow(brut)),
          reads_avant = sum(brut$Reads), reads_apres = sum(filt$Reads),
          pct_lectures_retirees = 100 * (1 - sum(filt$Reads) / sum(brut$Reads)),
          stringsAsFactors = FALSE)
      }

      if (!nrow(filt)) next
      p <- filt$Reads / sum(filt$Reads)   # renormalisation, cf. ci-dessus

      comp[[length(comp) + 1L]] <- data.frame(
        serie = sub("__.*$", "", cle), condition = condition,
        replicat = replicat, espece = espece, temps = tt, seuil = k,
        n_lignees = nrow(filt), reads = sum(filt$Reads),
        q0 = calculate_q_0(p), q1 = calculate_q_1(p),
        qinf = calculate_q_inf(p),
        stringsAsFactors = FALSE)
    }
  }
}

COUT <- do.call(rbind, cout)
COMP <- do.call(rbind, comp)

# --- raréfaction de q0 à profondeur commune ---

log_msg("")
log_msg("raréfaction de q0 à profondeur commune par série")

COMP$q0_rarefie <- NA_real_

for (s in unique(COMP$serie)) {
  for (esp in unique(COMP$espece[COMP$serie == s])) {

    idx <- COMP$serie == s & COMP$espece == esp
    if (!any(idx)) next
    cible <- min(COMP$reads[idx])
    if (!is.finite(cible) || cible < 1) next

    cle <- paste0(s, "__", esp)
    if (is.null(SERIES[[cle]])) next
    sel0  <- .prepare(SERIES[[cle]])          # préparé une seule fois
    n_pts <- table(sel0$ID)

    for (i in which(idx)) {
      sel <- sel0[sel0$Time == COMP$temps[i] &
                    sel0$ID %in% names(n_pts)[n_pts >= COMP$seuil[i]], ]
      if (!nrow(sel)) next
      COMP$q0_rarefie[i] <- rarefier_q0(sel$Reads, cible)
    }
  }
}

write.csv(COUT, file.path(D_TABLES, "diversite_filtre_cout.csv"),
          row.names = FALSE)
write.csv(COMP, file.path(D_TABLES, "diversite_filtre_comparaison.csv"),
          row.names = FALSE)

# --- ce que le filtre retire ---
log_msg("")
log_msg("1. COÛT DU FILTRE (seuil ", SEUIL_PERSISTANCE,
        " points) — médianes par espèce et par point")
log_msg(sprintf("   %-12s%-6s%16s%18s", "espece", "jour",
                "% lignees ret.", "% lectures ret."))

for (esp in sort(unique(COUT$espece))) {
  for (tt in sort(unique(COUT$temps))) {
    s <- COUT[COUT$espece == esp & COUT$temps == tt, ]
    if (!nrow(s)) next
    log_msg(sprintf("   %-12s%-6s%15.1f%%%17.1f%%", esp, tt,
                    median(s$pct_lignees_retirees),
                    median(s$pct_lectures_retirees)))
  }
  log_msg("")
}

log_msg("   Un pourcentage de LECTURES retirées élevé aux points tardifs")
log_msg("   confirme le diagnostic du module 8. Aux points précoces il doit")
log_msg("   rester faible — sinon le filtre coupe dans le vif.")

log_msg("")
log_msg("   détail Salmonella au dernier point de chaque série")
log_msg(sprintf("   %-14s%-6s%14s%18s", "condition", "repl",
                "% lignees ret.", "% lectures ret."))
s <- COUT[COUT$espece == "salmonella", ]
for (ser in sort(unique(s$serie))) {
  ss <- s[s$serie == ser, ]
  ss <- ss[ss$temps == max(ss$temps), ]
  log_msg(sprintf("   %-14s%-6s%13.1f%%%17.1f%%", ss$condition[1],
                  ss$replicat[1], ss$pct_lignees_retirees,
                  ss$pct_lectures_retirees))
}

# --- le gradient tient-il ? ---

log_msg("")
log_msg("2. GRADIENT DE DIVERSITÉ AU DERNIER POINT — q1")
log_msg("   mediane des replicats, par condition")

grad <- list()

for (esp in sort(unique(COMP$espece))) {
  for (cond in sort(unique(COMP$condition[COMP$espece == esp]))) {
    for (k in SEUILS_SENSIBILITE) {

      s <- COMP[COMP$espece == esp & COMP$condition == cond & COMP$seuil == k, ]
      if (!nrow(s)) next

      dern <- do.call(rbind, lapply(split(s, s$serie), function(x)
        x[which.max(x$temps), ]))

      grad[[length(grad) + 1L]] <- data.frame(
        espece = esp, condition = cond, seuil = k,
        n_series = nrow(dern),
        q0_rarefie = median(dern$q0_rarefie, na.rm = TRUE),
        q1   = median(dern$q1),
        qinf = median(dern$qinf),
        stringsAsFactors = FALSE)
    }
  }
}

GRAD <- do.call(rbind, grad)
write.csv(GRAD, file.path(D_TABLES, "diversite_filtre_gradient.csv"),
          row.names = FALSE)

for (esp in sort(unique(GRAD$espece))) {
  log_msg("")
  log_msg("   ", esp)
  log_msg(sprintf("   %-14s%14s%14s%14s", "condition",
                  "sans filtre", "seuil 2 pts", "seuil 3 pts"))
  for (cond in unique(GRAD$condition[GRAD$espece == esp])) {
    v <- vapply(SEUILS_SENSIBILITE, function(k) {
      x <- GRAD$q1[GRAD$espece == esp & GRAD$condition == cond &
                     GRAD$seuil == k]
      if (length(x)) x[1] else NA_real_
    }, numeric(1))
    log_msg(sprintf("   %-14s%14s%14s%14s", cond,
                    format(round(v[1]), big.mark = " "),
                    format(round(v[2]), big.mark = " "),
                    format(round(v[3]), big.mark = " ")))
  }
}

log_msg("")
log_msg("   Si l'ordre entre conditions est le meme dans les trois colonnes,")
log_msg("   le gradient est un fait biologique et le resultat est consolide.")
log_msg("   Si l'ordre change, il etait porte par les objets a point unique.")

# --- figures ---
if (requireNamespace("ggplot2", quietly = TRUE)) {

  library(ggplot2)
  theme_ici <- if (exists("theme_Publication")) theme_Publication else
    function(...) theme_bw()
  col_esp <- if (exists("especes.colors")) especes.colors else
    c(ecoli = "#0072B2", salmonella = "#D55E00")

  COMP$filtre <- factor(COMP$seuil, levels = SEUILS_SENSIBILITE,
                        labels = paste0(SEUILS_SENSIBILITE, " point(s) min."))

  p1 <- ggplot(COMP, aes(temps, q1, colour = filtre,
                         group = interaction(serie, filtre))) +
    geom_line(alpha = 0.75, linewidth = 0.6) +
    geom_point(size = 1.1) +
    facet_grid(espece ~ condition, scales = "free_y") +
    scale_y_log10() +
    scale_colour_manual(values = c("#999999", "#0072B2", "#D55E00"),
                        name = "filtre de persistance") +
    labs(x = "jour", y = "q1 (echelle log)",
         title = "Diversite avec et sans filtre de persistance",
         subtitle = paste("L'ecart entre les courbes mesure la contribution",
                          "des lignees a point unique.")) +
    theme_ici(base_size = 9)
  ggsave(file.path(D_FIGURES, "diversite_filtre_comparaison.pdf"), p1,
         width = 14, height = 7)

  GRAD$filtre <- factor(GRAD$seuil, levels = SEUILS_SENSIBILITE,
                        labels = paste0(SEUILS_SENSIBILITE, " point(s) min."))

  p2 <- ggplot(GRAD, aes(condition, q1, fill = filtre)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    facet_wrap(~ espece, scales = "free") +
    scale_y_log10() +
    scale_fill_manual(values = c("#999999", "#0072B2", "#D55E00"),
                      name = "filtre de persistance") +
    labs(x = NULL, y = "q1 au dernier point (echelle log)",
         title = "Le gradient de diversite survit-il au filtrage ?",
         subtitle = "Mediane des replicats.") +
    theme_ici(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(D_FIGURES, "diversite_filtre_gradient.pdf"), p2,
         width = 11, height = 6)

  log_msg("")
  log_msg("figures : ", D_FIGURES)
}

# --- fin ---
if (exists("log_end")) {
  ok <- tryCatch({ log_end(T_MODULE); TRUE }, error = function(e) FALSE)
  if (!ok) tryCatch(log_end(), error = function(e)
    log_msg("terminé en ",
            round(difftime(Sys.time(), T_MODULE, units = "secs")), " s"))
} else {
  log_msg("terminé en ",
          round(difftime(Sys.time(), T_MODULE, units = "secs")), " s")
}
