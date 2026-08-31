# Diversité mesurée sur la seule population fondatrice.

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

log_start("3_diversity_5 — diversité ancrée sur T0")
log_msg(length(SERIES), " séries")

# --- fonctions ---

calculate_q_0   <- function(p) sum(p > 0)
calculate_q_1   <- function(p) { p <- p[p > 0]; exp(-sum(p * log(p))) }
calculate_q_inf <- function(p) { p <- p[p > 0]; if (!length(p)) NA else 1 / max(p) }

rarefier_q0 <- function(x, n) {
  x <- x[x > 0]; N <- sum(x)
  if (n >= N) return(length(x))
  sum(1 - exp(lchoose(round(N - x), round(n)) - lchoose(round(N), round(n))))
}

.prepare <- function(d) {
  d$Time  <- as.numeric(as.character(d$Time))
  d$ID    <- as.character(d$ID)
  d$Reads <- as.numeric(d$Reads)
  d[d$Reads > 0, ]
}

ENSEMBLES <- list(
  "sans filtre" = function(d) unique(d$ID),
  "2 points"    = function(d) { n <- table(d$ID); names(n)[n >= 2] },
  "3 points"    = function(d) { n <- table(d$ID); names(n)[n >= 3] },
  "4 points"    = function(d) { n <- table(d$ID); names(n)[n >= 4] },
  "5 points"    = function(d) { n <- table(d$ID); names(n)[n >= 5] },
  "ancre T0"    = function(d) unique(d$ID[d$Time == 0])
)
ORDRE_ENS <- names(ENSEMBLES)

# --- calcul ---
cout <- list(); div <- list()

for (cle in names(SERIES)) {

  d <- .prepare(SERIES[[cle]])
  if (!nrow(d)) next

  base_serie <- sub("__.*$", "", cle)
  condition  <- sub("_R[0-9]+$", "", base_serie)
  replicat   <- sub("^.*_(R[0-9]+)$", "\\1", base_serie)
  espece     <- sub("^.*__", "", cle)
  temps_tous <- sort(unique(d$Time))

  for (nom_ens in ORDRE_ENS) {

    ids <- ENSEMBLES[[nom_ens]](d)
    de  <- d[d$ID %in% ids, ]

    for (tt in temps_tous) {

      brut <- d[d$Time == tt, ]
      filt <- de[de$Time == tt, ]
      if (!nrow(brut)) next

      if (nom_ens == "ancre T0") {
        cout[[length(cout) + 1L]] <- data.frame(
          serie = base_serie, condition = condition, replicat = replicat,
          espece = espece, temps = tt,
          pct_lignees_gardees = 100 * nrow(filt) / nrow(brut),
          pct_lectures_gardees = 100 * sum(filt$Reads) / sum(brut$Reads),
          stringsAsFactors = FALSE)
      }

      if (!nrow(filt)) next
      p <- filt$Reads / sum(filt$Reads)     # renormalisation obligatoire

      div[[length(div) + 1L]] <- data.frame(
        serie = base_serie, condition = condition, replicat = replicat,
        espece = espece, temps = tt, ensemble = nom_ens,
        n_lignees = nrow(filt), reads = sum(filt$Reads),
        q0 = calculate_q_0(p), q1 = calculate_q_1(p),
        qinf = calculate_q_inf(p),
        stringsAsFactors = FALSE)
    }
  }
}

COUT <- do.call(rbind, cout)
DIV  <- do.call(rbind, div)
DIV$ensemble <- factor(DIV$ensemble, levels = ORDRE_ENS)

# --- raréfaction de q0 ---

log_msg("raréfaction de q0 à profondeur commune")
DIV$q0_rarefie <- NA_real_

for (cle in names(SERIES)) {

  base_serie <- sub("__.*$", "", cle)
  espece     <- sub("^.*__", "", cle)
  idx <- DIV$serie == base_serie & DIV$espece == espece
  if (!any(idx)) next

  cible <- min(DIV$reads[idx])
  if (!is.finite(cible) || cible < 1) next

  d <- .prepare(SERIES[[cle]])

  for (nom_ens in ORDRE_ENS) {
    ids <- ENSEMBLES[[nom_ens]](d)
    for (i in which(idx & DIV$ensemble == nom_ens)) {
      sel <- d[d$Time == DIV$temps[i] & d$ID %in% ids, ]
      if (!nrow(sel)) next
      DIV$q0_rarefie[i] <- rarefier_q0(sel$Reads, cible)
    }
  }
}

write.csv(COUT, file.path(D_TABLES, "diversite_T0_cout.csv"), row.names = FALSE)
write.csv(DIV,  file.path(D_TABLES, "diversite_T0_convergence.csv"),
          row.names = FALSE)

# --- validation de l'ancrage ---
log_msg("")
log_msg("1. CE QUE L'ANCRAGE T0 CONSERVE — médianes par espèce et par point")
log_msg("   Contrôle : doit être proche de 100 % aux points précoces.")
log_msg(sprintf("   %-12s%-6s%18s%19s", "espece", "jour",
                "% lignees gardees", "% lectures gardees"))

for (esp in sort(unique(COUT$espece))) {
  for (tt in sort(unique(COUT$temps))) {
    s <- COUT[COUT$espece == esp & COUT$temps == tt, ]
    if (!nrow(s)) next
    log_msg(sprintf("   %-12s%-6s%17.1f%%%18.1f%%", esp, tt,
                    median(s$pct_lignees_gardees),
                    median(s$pct_lectures_gardees)))
  }
  log_msg("")
}

# --- convergence ---

.dernier <- function(x) do.call(rbind, lapply(split(x, x$serie), function(y)
  y[which.max(y$temps), ]))

log_msg("2. CONVERGENCE — q1 au dernier point, médiane des réplicats")

conv <- list()
for (esp in sort(unique(DIV$espece))) {
  log_msg("")
  log_msg("   ", esp)
  log_msg(sprintf("   %-12s%s", "condition",
                  paste(sprintf("%12s", ORDRE_ENS), collapse = "")))

  for (cond in sort(unique(DIV$condition[DIV$espece == esp]))) {
    v <- vapply(ORDRE_ENS, function(nom_ens) {
      s <- DIV[DIV$espece == esp & DIV$condition == cond &
                 DIV$ensemble == nom_ens, ]
      if (!nrow(s)) return(NA_real_)
      median(.dernier(s)$q1)
    }, numeric(1))

    conv[[length(conv) + 1L]] <- data.frame(
      espece = esp, condition = cond, ensemble = ORDRE_ENS,
      q1 = as.numeric(v), stringsAsFactors = FALSE)

    log_msg(sprintf("   %-12s%s", cond,
                    paste(sprintf("%12s", format(round(v), big.mark = " ")),
                          collapse = "")))
  }
}

CONV <- do.call(rbind, conv)

log_msg("")
log_msg("   Lire de gauche a droite : les colonnes 2 a 5 se resserrent-elles")
log_msg("   vers une valeur stable ? Et cette valeur est-elle du meme ordre")
log_msg("   que la colonne 'ancre T0', obtenue par un critere independant ?")
log_msg("   Deux methodes sans rapport qui convergent, c'est un fait.")

# --- gradient final, sur l'ancrage T0 ---
log_msg("")
log_msg("3. GRADIENT SOUS ANCRAGE T0 — dernier point, médiane des réplicats")
log_msg(sprintf("   %-12s%-8s%12s%12s%12s%10s", "espece", "condition",
                "q0 rarefie", "q1", "q-inf", "n series"))

grad <- list()
for (esp in sort(unique(DIV$espece))) {
  for (cond in sort(unique(DIV$condition[DIV$espece == esp]))) {

    s <- DIV[DIV$espece == esp & DIV$condition == cond &
               DIV$ensemble == "ancre T0", ]
    if (!nrow(s)) next
    dern <- .dernier(s)

    g <- data.frame(
      espece = esp, condition = cond, n_series = nrow(dern),
      q0_rarefie = median(dern$q0_rarefie, na.rm = TRUE),
      q1 = median(dern$q1), qinf = median(dern$qinf),
      q1_min = min(dern$q1), q1_max = max(dern$q1),
      stringsAsFactors = FALSE)
    grad[[length(grad) + 1L]] <- g

    log_msg(sprintf("   %-12s%-8s%12s%12s%12s%10s", esp, cond,
                    format(round(g$q0_rarefie), big.mark = " "),
                    format(round(g$q1), big.mark = " "),
                    format(round(g$qinf), big.mark = " "), g$n_series))
  }
  log_msg("")
}

GRAD <- do.call(rbind, grad)
write.csv(GRAD, file.path(D_TABLES, "diversite_T0_gradient.csv"),
          row.names = FALSE)

log_msg("   q1_min et q1_max entre réplicats sont dans le fichier csv :")
log_msg("   un gradient dont les intervalles se chevauchent n'en est pas un.")

# --- figures ---
if (requireNamespace("ggplot2", quietly = TRUE)) {

  library(ggplot2)
  theme_ici <- if (exists("theme_Publication")) theme_Publication else
    function(...) theme_bw()

  CONV$ensemble <- factor(CONV$ensemble, levels = ORDRE_ENS)

  p1 <- ggplot(CONV, aes(ensemble, q1, colour = condition, group = condition)) +
    geom_line(linewidth = 0.8) + geom_point(size = 2) +
    facet_wrap(~ espece, scales = "free_y") +
    scale_y_log10() +
    labs(x = NULL, y = "q1 au dernier point (echelle log)",
         title = "Convergence du gradient selon le critere de selection",
         subtitle = paste("Les quatre filtres de persistance, puis l'ancrage",
                          "T0 obtenu par un critere independant.")) +
    theme_ici(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(D_FIGURES, "diversite_T0_convergence.pdf"), p1,
         width = 12, height = 6)

  sub_traj <- DIV[DIV$ensemble %in% c("sans filtre", "ancre T0"), ]
  p2 <- ggplot(sub_traj, aes(temps, q1, colour = ensemble,
                             group = interaction(serie, ensemble))) +
    geom_line(alpha = 0.8, linewidth = 0.6) + geom_point(size = 1.1) +
    facet_grid(espece ~ condition, scales = "free_y") +
    scale_y_log10() +
    scale_colour_manual(values = c("sans filtre" = "#999999",
                                   "ancre T0" = "#0072B2"), name = NULL) +
    labs(x = "jour", y = "q1 (echelle log)",
         title = "Trajectoires de diversite, brutes et ancrees sur T0",
         subtitle = paste("L'ecart n'apparait qu'a partir de D6 :",
                          "c'est la signature du probleme, pas du filtre.")) +
    theme_ici(base_size = 9)
  ggsave(file.path(D_FIGURES, "diversite_T0_trajectoires.pdf"), p2,
         width = 14, height = 7)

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
