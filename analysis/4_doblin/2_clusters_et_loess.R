# Doblin, étape 2 : découpe, courbes LOESS, comportements.
# Portage de M. Gencel, plot_clusters_and_loess() et apply_LOESS().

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
D_DOBLIN  <- file.path(dirname(D_TABLES), "doblin")
D_CLUST   <- file.path(D_DOBLIN, "clusters")
dir.create(D_CLUST, recursive = TRUE, showWarnings = FALSE)

for (p in c("readr", "reshape2", "ggplot2"))
  if (!requireNamespace(p, quietly = TRUE)) stop("package manquant : ", p)
library(ggplot2)

# --- paramètres ---
MIN_MEMBRES   <- 8       # min_members, valeur de référence
FREQ_PETITS   <- 1e-3    # min_freq_ignored_clusters
LOESS_SPAN    <- 0.2     # span LOESS initial
SEUIL_FORME   <- 0.5     # log10 ; 0,5 = un facteur 3. Cf. classer_forme()

SEUILS_MANUELS <- NULL

# --- fonctions ---
adjust_span <- function(x, y, span) {
  if (any(is.nan(x)) || any(is.infinite(x)) ||
      any(is.nan(y)) || any(is.infinite(y)))
    stop("valeurs NaN ou Inf (adjust_span)")
  fit <- suppressWarnings(loess(log10(y + 1e-7) ~ x, span = span))
  composants <- c("enp", "s", "one.delta", "two.delta", "trace.hat",
                  "divisor", "robust", "pars", "kd")
  if (any(is.na(fit[composants])) || inherits(fit, "warning")) {
    if (span < 1) adjust_span(x, y, span + 0.1) else stop("span")
  } else fit
}

ordonner_clusters <- function(long) {

  t_max <- max(long$Time)
  moy <- aggregate(Frequency ~ cluster, data = long[long$Time == t_max, ],
                   FUN = mean)
  names(moy)[2] <- "average"

  persistants <- moy[moy$average > 0, ]
  persistants <- persistants[order(-persistants$average), ]

  eteints <- moy[moy$average == 0, ]
  if (nrow(eteints)) {
    cum <- aggregate(Frequency ~ cluster + Time, data = long, FUN = sum)
    disparition <- sapply(eteints$cluster, function(cl) {
      z <- cum[cum$cluster == cl & cum$Frequency == 0, ]
      if (!nrow(z)) NA else min(z$Time)
    })
    eteints <- eteints[order(-disparition), ]   # du dernier disparu au premier
  }

  ordre <- rbind(persistants, eteints)
  ordre$cluster_order <- seq_len(nrow(ordre))
  ordre[, c("cluster", "cluster_order")]
}

classer_forme <- function(v) {
  n <- length(v)
  debut <- mean(v[1:max(1, round(n * 0.15))])
  fin   <- mean(v[(n - max(1, round(n * 0.15)) + 1):n])
  i_max <- which.max(v); i_min <- which.min(v)
  bilan <- fin - debut
  montee_puis_chute <- (v[i_max] - debut > SEUIL_FORME) &&
                       (v[i_max] - fin > SEUIL_FORME) &&
                       i_max > n * 0.1 && i_max < n * 0.9
  creux <- (debut - v[i_min] > SEUIL_FORME) && (fin - v[i_min] > SEUIL_FORME) &&
           i_min > n * 0.1 && i_min < n * 0.9
  if (montee_puis_chute) "transitoire"
  else if (creux)                 "creux"
  else if (bilan >  SEUIL_FORME)  "croissance"
  else if (bilan < -SEUIL_FORME)  "declin"
  else                            "stable"
}

traiter <- function(cle, seuil, etiquette) {

  f_rds <- file.path(D_DOBLIN, paste0(cle, "_hclust.rds"))
  f_csv <- file.path(D_DOBLIN, paste0(cle, "_filtered.csv"))
  if (!file.exists(f_rds) || !file.exists(f_csv)) return(NULL)

  obj <- readRDS(f_rds)
  x <- read.csv(f_csv, check.names = FALSE, stringsAsFactors = FALSE)
  meta <- c("ID", "mean", "max", "points", "reads_total", "points_hors_t0")
  freq <- as.matrix(x[, !(names(x) %in% meta), drop = FALSE])
  temps <- as.numeric(colnames(freq))

  if (nrow(freq) != length(obj$clust$order)) {
    log_msg("      desaccord entre le rds et le csv, serie ignoree"); return(NULL)
  }

  cl <- cutree(obj$clust, h = seuil)

  long <- data.frame(
    ID        = rep(x$ID, times = ncol(freq)),
    Time      = rep(temps, each = nrow(freq)),
    Frequency = as.numeric(freq),
    cluster   = rep(cl, times = ncol(freq)),
    stringsAsFactors = FALSE)

  taille <- tapply(long$ID, long$cluster, function(i) length(unique(i)))
  moy_cl <- tapply(long$Frequency, long$cluster, mean)
  gardes <- names(taille)[taille >= MIN_MEMBRES |
                          moy_cl[names(taille)] >= FREQ_PETITS]
  long <- long[as.character(long$cluster) %in% gardes, ]
  if (!nrow(long)) return(NULL)

  ordre <- ordonner_clusters(long)
  long <- merge(long, ordre, by = "cluster")
  long$cluster <- long$cluster_order; long$cluster_order <- NULL

  xx <- seq(min(temps), max(temps),
            length.out = (max(temps) - min(temps)) * 10 + 1)
  courbes <- do.call(rbind, lapply(sort(unique(long$cluster)), function(k) {
    g <- long[long$cluster == k, ]
    fit <- tryCatch(adjust_span(g$Time, g$Frequency, LOESS_SPAN),
                    error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    data.frame(cluster = k, time = xx,
               value = as.numeric(predict(fit, xx)), stringsAsFactors = FALSE)
  }))
  if (is.null(courbes)) return(NULL)

  t_max <- max(long$Time)
  desc <- do.call(rbind, lapply(sort(unique(courbes$cluster)), function(k) {
    v <- courbes$value[courbes$cluster == k]
    g <- long[long$cluster == k, ]
    data.frame(
      serie = cle, decoupe = etiquette, seuil = seuil, cluster = k,
      n_lignees = length(unique(g$ID)),
      freq_finale = mean(g$Frequency[g$Time == t_max]),
      freq_max = max(g$Frequency),
      forme = classer_forme(v),
      stringsAsFactors = FALSE)
  }))

  pal <- if (exists("cluster.colors")) cluster.colors else
    rep(c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00",
          "#56B4E9", "#F0E442", "#999999"), 20)
  theme_ici <- if (exists("theme_Publication")) theme_Publication else
    function(...) theme_bw()

  lp <- long; lp$Frequency <- pmax(lp$Frequency, 1e-7)
  p1 <- ggplot(lp, aes(Time, Frequency)) +
    geom_line(aes(group = ID), colour = "grey65", alpha = 0.5,
              linewidth = 0.3) +
    geom_line(data = courbes, aes(time, 10^value), colour = "black",
              linewidth = 0.9) +
    facet_wrap(~ cluster, scales = "fixed") +
    scale_y_log10() + scale_x_continuous(breaks = temps) +
    labs(x = "jour", y = "frequence de la lignee",
         title = paste0(cle, " — ", etiquette, " (seuil ", seuil, ")"),
         subtitle = "gris : lignees individuelles | noir : LOESS du cluster") +
    theme_ici(base_size = 9)
  suppressWarnings(ggsave(file.path(D_CLUST,
    paste0(cle, "_", etiquette, "_clusters.pdf")), p1, width = 12, height = 8))

  courbes$cl <- factor(courbes$cluster)
  p2 <- ggplot(courbes, aes(time, 10^value, colour = cl)) +
    geom_line(linewidth = 1.1) +
    scale_y_log10() + scale_x_continuous(breaks = temps) +
    scale_colour_manual(values = pal[seq_len(nlevels(courbes$cl))],
                        name = "cluster") +
    labs(x = "jour", y = "frequence",
         title = paste0(cle, " — ", etiquette, " (seuil ", seuil, ")")) +
    theme_ici(base_size = 11)
  suppressWarnings(ggsave(file.path(D_CLUST,
    paste0(cle, "_", etiquette, "_loess.pdf")), p2, width = 9, height = 6))

  desc
}

# --- seuils ---
log_start("4_doblin_2 — découpe, LOESS et comportements")

f_seuils <- file.path(D_TABLES, "doblin_seuils_proposes.csv")
if (!file.exists(f_seuils))
  stop("doblin_seuils_proposes.csv introuvable : lancer d'abord le module 1")
SEU <- read.csv(f_seuils, stringsAsFactors = FALSE)

if (!is.null(SEUILS_MANUELS)) {
  i <- match(names(SEUILS_MANUELS), SEU$serie)
  SEU$seuil_auto[i[!is.na(i)]] <- SEUILS_MANUELS[!is.na(i)]
  log_msg(sum(!is.na(i)), " seuils imposes a la main")
}

SEU$espece <- sub("^.*__", "", SEU$serie)

commun <- tapply(SEU$seuil_auto, SEU$espece, median)
log_msg("")
log_msg("SEUILS COMMUNS (medianes par espece)")
for (e in names(commun))
  log_msg(sprintf("   %-14s%6.2f   (n = %d series)", e, commun[e],
                  sum(SEU$espece == e)))

# --- exécution ---
res <- list()

for (i in seq_len(nrow(SEU))) {

  cle <- SEU$serie[i]
  log_msg(""); log_msg("   ", cle)

  a <- traiter(cle, SEU$seuil_auto[i], "propre")
  if (!is.null(a))
    log_msg(sprintf("      seuil propre %.2f : %d clusters | %s",
                    SEU$seuil_auto[i], nrow(a),
                    paste(names(table(a$forme)), table(a$forme),
                          sep = " x", collapse = ", ")))
  else log_msg("      seuil propre : aucun cluster retenu")

  sc <- round(as.numeric(commun[SEU$espece[i]]), 2)
  b <- traiter(cle, sc, "commun")
  if (!is.null(b))
    log_msg(sprintf("      seuil commun %.2f : %d clusters | %s",
                    sc, nrow(b),
                    paste(names(table(b$forme)), table(b$forme),
                          sep = " x", collapse = ", ")))

  res[[length(res) + 1L]] <- rbind(a, b)
}

CL <- do.call(rbind, res)
CL$condition <- sub("_R[0-9]+$", "", sub("__.*$", "", CL$serie))
CL$replicat  <- sub("^.*_(R[0-9]+)$", "\\1", sub("__.*$", "", CL$serie))
CL$espece    <- sub("^.*__", "", CL$serie)
write.csv(CL, file.path(D_TABLES, "doblin_clusters.csv"), row.names = FALSE)

# --- comparaison entre conditions, au seuil commun ---
CC <- CL[CL$decoupe == "commun", ]

log_msg("")
log_msg("COMPORTEMENTS PAR CONDITION — seuil commun uniquement")
log_msg("   (mediane du nombre de clusters sur les 3 replicats)")

comp <- list()
for (esp in sort(unique(CC$espece))) {
  log_msg(""); log_msg("   ", esp)
  formes <- sort(unique(CC$forme))
  log_msg(sprintf("   %-12s%10s%s", "condition", "clusters",
                  paste(sprintf("%13s", formes), collapse = "")))
  for (cond in sort(unique(CC$condition[CC$espece == esp]))) {
    s <- CC[CC$espece == esp & CC$condition == cond, ]
    par_rep <- table(s$serie)
    v <- vapply(formes, function(f)
      median(vapply(split(s, s$serie), function(y) sum(y$forme == f),
                    numeric(1))), numeric(1))
    log_msg(sprintf("   %-12s%10.1f%s", cond, median(as.numeric(par_rep)),
                    paste(sprintf("%13.1f", v), collapse = "")))
    comp[[length(comp) + 1L]] <- data.frame(
      espece = esp, condition = cond,
      n_clusters_median = median(as.numeric(par_rep)),
      forme = formes, n_median = as.numeric(v), stringsAsFactors = FALSE)
  }
}

COMP <- do.call(rbind, comp)
write.csv(COMP, file.path(D_TABLES, "doblin_comportements.csv"),
          row.names = FALSE)

theme_ici <- if (exists("theme_Publication")) theme_Publication else
  function(...) theme_bw()
p <- ggplot(COMP, aes(condition, n_median, fill = forme)) +
  geom_col(position = "stack") +
  facet_wrap(~ espece, scales = "free") +
  labs(x = NULL, y = "nombre de clusters (mediane des replicats)",
       title = "Comportements dynamiques par condition",
       subtitle = "Seuil de decoupe commun a l'espece : comparaison licite.") +
  theme_ici(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
suppressWarnings(ggsave(file.path(D_FIGURES, "doblin_comportements.pdf"), p,
                        width = 11, height = 6))

log_msg("")
log_msg("   Rappel : seules les lignes 'commun' de doblin_clusters.csv")
log_msg("   autorisent une comparaison entre conditions.")
log_msg("")
log_msg("figures : ", D_CLUST, " et ", D_FIGURES)

if (exists("log_end")) {
  ok <- tryCatch({ log_end(T_MODULE); TRUE }, error = function(e) FALSE)
  if (!ok) tryCatch(log_end(), error = function(e)
    log_msg("terminé en ",
            round(difftime(Sys.time(), T_MODULE, units = "secs")), " s"))
} else {
  log_msg("terminé en ",
          round(difftime(Sys.time(), T_MODULE, units = "secs")), " s")
}
