# Le DCM dépend-il du nombre de clusters ?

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

library(ggplot2)

# --- paramètres, alignés sur 5_DCM/1 ---
MIN_CL          <- 2
MAX_CL_TEST     <- 8      # on teste au-dela de la limite pour voir la falaise
COND_MAX        <- 1e12   # au-dela : singuliere, exclue du verdict
COUVERTURE_MIN  <- 0.50
SEUIL_NUL       <- 0.01   # |lambda| sous ce seuil : dynamique a l'arret
MIN_MEMBRES     <- 8
LOESS_SPAN      <- 0.2
RESOLUTION      <- 10
FEN_DEBUT       <- 3      # jours
FEN_PAS         <- 1      # jours

# --- fonctions ---
adjust_span <- function(x, y, span) {
  fit <- suppressWarnings(loess(log10(y + 1e-7) ~ x, span = span))
  comp <- c("enp","s","one.delta","two.delta","trace.hat","divisor",
            "robust","pars","kd")
  if (any(is.na(fit[comp])) || inherits(fit, "warning")) {
    if (span < 1) adjust_span(x, y, span + 0.1) else stop("span")
  } else fit
}

derivee <- function(z, xx) diff(z, lag = 2) / diff(xx, lag = 2)

dcm_a_hauteur <- function(freq, temps, clust, h) {

  cl <- cutree(clust, h = h)
  taille <- table(cl)
  gardes <- as.integer(names(taille)[taille >= MIN_MEMBRES])
  if (length(gardes) < MIN_CL) return(NULL)

  xx <- seq(min(temps), max(temps),
            length.out = (max(temps) - min(temps)) * RESOLUTION + 1)
  moy <- vapply(gardes, function(k) mean(freq[cl == k, ncol(freq)]), numeric(1))
  gardes <- gardes[order(-moy)]

  zs <- list(); enps <- numeric(0); n_lign <- 0
  for (k in gardes) {
    idx <- which(cl == k)
    g <- data.frame(Time = rep(temps, each = length(idx)),
                    Frequency = as.numeric(freq[idx, , drop = FALSE]))
    fit <- tryCatch(adjust_span(g$Time, g$Frequency, LOESS_SPAN),
                    error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    zs[[length(zs) + 1L]] <- as.numeric(predict(fit, xx))
    enps <- c(enps, fit$enp); n_lign <- n_lign + length(idx)
  }
  Z <- do.call(cbind, zs)
  if (ncol(Z) < MIN_CL || any(!is.finite(Z))) return(NULL)

  DZ <- apply(Z, 2, derivee, xx = xx)
  n_der <- nrow(DZ)
  spots <- seq(from = max(3, round(FEN_DEBUT * RESOLUTION)), to = n_der,
               by = max(1, round(FEN_PAS * RESOLUTION)))
  if (spots[length(spots)] != n_der) spots <- c(spots, n_der)
  sp <- spots[length(spots)]

  Jf <- sapply(seq_len(ncol(DZ)), function(i)
    sapply(seq_len(ncol(Z)), function(j)
      cov(DZ[seq_len(sp), i], Z[seq_len(sp), j])))

  e <- eigen(Jf, symmetric = FALSE)$values
  e1 <- e[which.max(Mod(e))]

  list(n_clusters = ncol(Z), n_lignees = n_lign, enp_median = median(enps),
       Re = Re(e1), Im = Im(e1), Mod = Mod(e1), rang = qr(Jf)$rank,
       cond = tryCatch(kappa(Jf), error = function(err) Inf))
}

# --- exécution ---
log_start("5_DCM_2 — sensibilité au nombre de clusters")

COH <- read.csv(file.path(D_TABLES, "doblin_coherence.csv"),
                stringsAsFactors = FALSE)
cles <- unique(COH$serie)

log_msg("test de ", MIN_CL, " a ", MAX_CL_TEST, " clusters, SANS filtre de coherence")
log_msg("verdict rendu uniquement sur les decoupes valides : cond(J) <= ",
        format(COND_MAX, scientific = TRUE), " et couverture >= ",
        100 * COUVERTURE_MIN, " %")

res <- list()

for (cle in cles) {

  f_rds <- file.path(D_DOBLIN, paste0(cle, "_hclust.rds"))
  f_csv <- file.path(D_DOBLIN, paste0(cle, "_filtered.csv"))
  if (!file.exists(f_rds) || !file.exists(f_csv)) next

  obj <- readRDS(f_rds)
  x <- read.csv(f_csv, check.names = FALSE, stringsAsFactors = FALSE)
  meta <- c("ID","mean","max","points","reads_total","points_hors_t0")
  freq <- as.matrix(x[, !(names(x) %in% meta), drop = FALSE])
  temps <- as.numeric(colnames(freq))
  n_total <- nrow(freq)

  s <- COH[COH$serie == cle & !COH$est_seuil_retenu &
           COH$n_clusters >= MIN_CL & COH$n_clusters <= MAX_CL_TEST, ]
  if (!nrow(s)) { log_msg("   ", cle, " : aucune hauteur testable"); next }
  s <- s[order(s$n_clusters, -s$n_lignees), ]
  s <- s[!duplicated(s$n_clusters), ]

  log_msg(""); log_msg("   ", cle, "  (", nrow(s), " decoupes)")
  log_msg(sprintf("      %-9s%-9s%-9s%-13s%-11s%-22s%s", "clusters", "hauteur",
                  "coherence", "lignees", "cond(J)", "lambda_1 (Re, Im)",
                  "valide"))

  for (i in seq_len(nrow(s))) {
    d <- tryCatch(dcm_a_hauteur(freq, temps, obj$clust, s$hauteur[i]),
                  error = function(e) NULL)
    if (is.null(d)) next
    couv <- d$n_lignees / n_total
    valide <- d$cond <= COND_MAX && couv >= COUVERTURE_MIN
    motif <- if (valide) "oui" else
             if (d$cond > COND_MAX) "non — singuliere" else "non — couverture"
    log_msg(sprintf("      %-9d%-9.2f%-9.2f%-13s%-11.3g%-22s%s",
                    d$n_clusters, s$hauteur[i], s$r_median[i],
                    sprintf("%d (%.0f%%)", d$n_lignees, 100 * couv),
                    d$cond, sprintf("%.3g %+.3g i", d$Re, d$Im), motif))
    res[[length(res) + 1L]] <- data.frame(
      serie = cle, espece = sub("^.*__", "", cle),
      condition = sub("_R[0-9]+$", "", sub("__.*$", "", cle)),
      hauteur = s$hauteur[i], n_clusters = d$n_clusters,
      coherence = s$r_median[i], n_lignees = d$n_lignees, n_total = n_total,
      pct_lignees = round(100 * couv, 1), enp = round(d$enp_median, 2),
      rang = d$rang, cond = d$cond, valide = valide,
      Re = d$Re, Im = d$Im, Mod = d$Mod, stringsAsFactors = FALSE)
  }
}

S <- do.call(rbind, res)
write.csv(S, file.path(D_TABLES, "dcm_sensibilite.csv"), row.names = FALSE)

# --- verdict — sur les découpes valides seulement ---
log_msg("")
log_msg("VERDICT — sur les découpes VALIDES uniquement")
log_msg(sprintf("   %-26s %5s %12s %18s  %s", "serie", "n", "signe de Re",
                "|lambda| min-max", "conclusion"))

verdicts <- list()
for (cle in unique(S$serie)) {

  s <- S[S$serie == cle & S$valide, ]
  n_rejetees <- sum(S$serie == cle & !S$valide)

  if (nrow(s) < 2) {
    concl <- if (nrow(s) == 1) "une seule decoupe valide" else "aucune decoupe valide"
    log_msg(sprintf("   %-26s %5d %12s %18s  %s", cle, nrow(s), "—", "—", concl))
    verdicts[[length(verdicts) + 1L]] <- data.frame(
      serie = cle, n_valides = nrow(s), n_rejetees = n_rejetees,
      signe_stable = NA, rapport_module = NA_real_, conclusion = concl,
      stringsAsFactors = FALSE)
    next
  }

  signes <- sign(s$Re)
  signe_stable <- length(unique(signes[signes != 0])) <= 1
  rapport <- max(s$Mod) / max(min(s$Mod), .Machine$double.eps)
  tout_petit <- max(abs(s$Re)) < SEUIL_NUL

  concl <- if (!signe_stable && tout_petit) "frole zero — dynamique a l'arret"
           else if (!signe_stable)          "NON ROBUSTE"
           else if (rapport <= 2)           "robuste"
           else                             "signe sur, module variable"

  log_msg(sprintf("   %-26s %5d %12s %18s  %s", cle, nrow(s),
                  if (signe_stable) (if (signes[1] > 0) "toujours +" else
                                     "toujours -") else "bascule",
                  sprintf("%.3g - %.3g", min(s$Mod), max(s$Mod)), concl))

  verdicts[[length(verdicts) + 1L]] <- data.frame(
    serie = cle, n_valides = nrow(s), n_rejetees = n_rejetees,
    signe_stable = signe_stable, rapport_module = round(rapport, 2),
    conclusion = concl, stringsAsFactors = FALSE)
}
V <- do.call(rbind, verdicts)
write.csv(V, file.path(D_TABLES, "dcm_sensibilite_verdict.csv"),
          row.names = FALSE)

log_msg("")
for (c in c("robuste", "signe sur, module variable",
            "frole zero — dynamique a l'arret", "NON ROBUSTE",
            "une seule decoupe valide")) {
  n <- sum(V$conclusion == c)
  if (n) log_msg(sprintf("   %-38s %d serie(s)", c, n))
}

log_msg("")
log_msg("DÉCOUPES REJETÉES")
log_msg("   ", sum(!S$valide), " sur ", nrow(S), " — dont ",
        sum(!S$valide & S$cond > COND_MAX), " numeriquement singulieres")
sing <- S[S$cond > COND_MAX, ]
if (nrow(sing))
  log_msg("   Les singulieres ont toutes ", min(sing$n_clusters), " clusters ou plus ; ",
          "cond median ", sprintf("%.1g", median(sing$cond)))

log_msg("")
log_msg("DEGRÉS DE LIBERTÉ EFFECTIFS DES LOESS (enp)")
log_msg(sprintf("   mediane %.1f | intervalle %.1f - %.1f",
                median(S$enp), min(S$enp), max(S$enp)))
log_msg("   Une courbe lissee sur 7 points en vaut typiquement 3 a 5.")
log_msg("   A 6,4, la LOESS n'ajuste plus : elle interpole. Tester")
log_msg("   DCM_LOESS_SPAN a 0,5 dans le module 1 abaisserait cette valeur.")

# --- figures ---
theme_ici <- if (exists("theme_Publication")) theme_Publication else
  function(...) theme_bw()

p1 <- ggplot(S[S$valide, ], aes(n_clusters, Re, colour = condition,
                                group = serie)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_line(linewidth = 0.7) + geom_point(size = 1.6) +
  geom_point(data = S[!S$valide, ], shape = 4, size = 1.6, alpha = 0.5) +
  facet_wrap(~ espece, scales = "free_y") +
  scale_x_continuous(breaks = MIN_CL:MAX_CL_TEST) +
  labs(x = "nombre de clusters", y = "Re(lambda_1) a la derniere fenetre",
       title = "Le signe de la valeur propre depend-il de la decoupe ?",
       subtitle = paste("Points relies : decoupes valides. Croix : rejetees",
                        "(matrice singuliere ou couverture insuffisante).")) +
  theme_ici(base_size = 10)
suppressWarnings(ggsave(file.path(D_FIGURES, "dcm_sensibilite_signe.pdf"), p1,
                        width = 11, height = 6))

p2 <- ggplot(S[S$valide, ], aes(n_clusters, Mod, colour = condition,
                                group = serie)) +
  geom_line(linewidth = 0.7) + geom_point(size = 1.6) +
  facet_wrap(~ espece) + scale_y_log10() +
  scale_x_continuous(breaks = MIN_CL:MAX_CL_TEST) +
  labs(x = "nombre de clusters", y = "|lambda_1| (echelle log)",
       title = "La vitesse de la dynamique depend-elle de la decoupe ?",
       subtitle = "Decoupes valides uniquement. Une ligne plate = mesure stable.") +
  theme_ici(base_size = 10)
suppressWarnings(ggsave(file.path(D_FIGURES, "dcm_sensibilite_module.pdf"), p2,
                        width = 11, height = 6))

log_msg(""); log_msg("figures : ", D_FIGURES)

if (exists("log_end")) {
  ok <- tryCatch({ log_end(T_MODULE); TRUE }, error = function(e) FALSE)
  if (!ok) tryCatch(log_end(), error = function(e)
    log_msg("terminé en ",
            round(difftime(Sys.time(), T_MODULE, units = "secs")), " s"))
} else {
  log_msg("terminé en ",
          round(difftime(Sys.time(), T_MODULE, units = "secs")), " s")
}
