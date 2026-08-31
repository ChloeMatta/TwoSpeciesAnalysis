# Intervalle de confiance sur la valeur propre dominante.

T_MODULE <- Sys.time()
set.seed(4321)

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

# --- paramètres ---
B_BOOT               <- 200
BOOT_MAX_PAR_CLUSTER <- 400
MIN_MEMBRES          <- 8
LOESS_SPAN           <- 0.2
RESOLUTION           <- 10
FEN_DEBUT            <- 3
FEN_PAS              <- 1

BOOT_ESPECES <- c("salmonella")   # NULL pour tout traiter (~1 h)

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

une_realisation <- function(freq, temps, groupes) {

  xx <- seq(min(temps), max(temps),
            length.out = (max(temps) - min(temps)) * RESOLUTION + 1)

  zs <- list()
  for (idx in groupes) {
    g <- data.frame(Time = rep(temps, each = length(idx)),
                    Frequency = as.numeric(freq[idx, , drop = FALSE]))
    fit <- tryCatch(adjust_span(g$Time, g$Frequency, LOESS_SPAN),
                    error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    zs[[length(zs) + 1L]] <- as.numeric(predict(fit, xx))
  }
  Z <- do.call(cbind, zs)
  if (any(!is.finite(Z))) return(NULL)

  DZ <- apply(Z, 2, derivee, xx = xx)
  n_der <- nrow(DZ)
  spots <- seq(from = max(3, round(FEN_DEBUT * RESOLUTION)), to = n_der,
               by = max(1, round(FEN_PAS * RESOLUTION)))
  sp <- if (spots[length(spots)] == n_der) spots[length(spots)] else n_der

  J <- sapply(seq_len(ncol(DZ)), function(i)
    sapply(seq_len(ncol(Z)), function(j)
      cov(DZ[seq_len(sp), i], Z[seq_len(sp), j])))

  e <- eigen(J, symmetric = FALSE)$values
  e1 <- e[which.max(Mod(e))]
  c(Re = Re(e1), Im = Im(e1), Mod = Mod(e1))
}

plafonner <- function(idx) {
  if (length(idx) <= BOOT_MAX_PAR_CLUSTER) idx
  else sample(idx, BOOT_MAX_PAR_CLUSTER)
}

# --- exécution ---
log_start("5_DCM_3 — bootstrap sur la valeur propre dominante")

BIL <- read.csv(file.path(D_TABLES, "dcm_bilan.csv"), stringsAsFactors = FALSE)
BIL <- BIL[!is.na(BIL$hauteur), ]
BIL$espece <- sub("^.*__", "", BIL$serie)
if (!is.null(BOOT_ESPECES)) BIL <- BIL[BIL$espece %in% BOOT_ESPECES, ]

log_msg(B_BOOT, " tirages | plafond ", BOOT_MAX_PAR_CLUSTER,
        " lignees par cluster | ", nrow(BIL), " series")

res <- list(); tirages <- list()

for (i in seq_len(nrow(BIL))) {

  cle <- BIL$serie[i]; h <- BIL$hauteur[i]
  f_rds <- file.path(D_DOBLIN, paste0(cle, "_hclust.rds"))
  f_csv <- file.path(D_DOBLIN, paste0(cle, "_filtered.csv"))
  if (!file.exists(f_rds) || !file.exists(f_csv)) next

  obj <- readRDS(f_rds)
  x <- read.csv(f_csv, check.names = FALSE, stringsAsFactors = FALSE)
  meta <- c("ID","mean","max","points","reads_total","points_hors_t0")
  freq <- as.matrix(x[, !(names(x) %in% meta), drop = FALSE])
  temps <- as.numeric(colnames(freq))

  cl <- cutree(obj$clust, h = h)
  taille <- table(cl)
  gardes <- as.integer(names(taille)[taille >= MIN_MEMBRES])
  if (length(gardes) < 2) next
  moy <- vapply(gardes, function(k) mean(freq[cl == k, ncol(freq)]), numeric(1))
  gardes <- gardes[order(-moy)]
  groupes0 <- lapply(gardes, function(k) which(cl == k))

  ref <- une_realisation(freq, temps, lapply(groupes0, plafonner))
  if (is.null(ref)) { log_msg("   ", cle, " : reference impossible"); next }

  vals <- matrix(NA_real_, nrow = B_BOOT, ncol = 3,
                 dimnames = list(NULL, c("Re","Im","Mod")))
  for (b in seq_len(B_BOOT)) {
    gb <- lapply(groupes0, function(idx)
      plafonner(sample(idx, length(idx), replace = TRUE)))
    v <- tryCatch(une_realisation(freq, temps, gb), error = function(e) NULL)
    if (!is.null(v)) vals[b, ] <- v
  }
  vals <- vals[stats::complete.cases(vals), , drop = FALSE]
  if (nrow(vals) < 20) { log_msg("   ", cle, " : trop d'echecs"); next }

  q <- stats::quantile(vals[, "Re"], c(0.025, 0.5, 0.975))
  p_pos <- mean(vals[, "Re"] > 0)
  verdict <- if (q[1] > 0) "divergence etablie"
             else if (q[3] < 0) "retour a l'equilibre etabli"
             else "indiscernable de zero"

  log_msg(sprintf("   %-26s Re = %+.4f  IC95 [%+.4f ; %+.4f]  P(Re>0) = %.2f  %s",
                  cle, ref["Re"], q[1], q[3], p_pos, verdict))

  res[[length(res) + 1L]] <- data.frame(
    serie = cle, espece = BIL$espece[i],
    condition = sub("_R[0-9]+$", "", sub("__.*$", "", cle)),
    hauteur = h, n_tirages = nrow(vals),
    Re_ref = ref["Re"], Re_median = q[2], Re_bas = q[1], Re_haut = q[3],
    P_positif = p_pos, Mod_median = median(vals[, "Mod"]),
    verdict = verdict, stringsAsFactors = FALSE)

  tirages[[length(tirages) + 1L]] <- data.frame(
    serie = cle, espece = BIL$espece[i],
    condition = sub("_R[0-9]+$", "", sub("__.*$", "", cle)),
    Re = vals[, "Re"], Mod = vals[, "Mod"], stringsAsFactors = FALSE)
}

R <- do.call(rbind, res); rownames(R) <- NULL
write.csv(R, file.path(D_TABLES, "dcm_bootstrap.csv"), row.names = FALSE)
TT <- do.call(rbind, tirages)
write.csv(TT, file.path(D_TABLES, "dcm_bootstrap_tirages.csv"),
          row.names = FALSE)

# --- synthèse par condition — signe et vitesse jugés séparément ---
log_msg("")
log_msg("SYNTHÈSE PAR CONDITION")
log_msg("   Le SIGNE et la VITESSE sont jugés séparément : trois réplicats")
log_msg("   tous positifs s'accordent sur le signe même si leurs intervalles")
log_msg("   ne se recouvrent pas — ils divergent simplement à des rythmes")
log_msg("   différents. Une vraie incompatibilité exige un réplicat")
log_msg("   strictement positif face à un autre strictement négatif.")
log_msg("")
log_msg(sprintf("   %-12s %-11s %-34s %-11s %s", "condition", "espece",
                "estimations ponctuelles", "vitesse", "conclusion"))

synth <- list()
for (esp in unique(R$espece)) {
  for (cond in unique(R$condition[R$espece == esp])) {

    s <- R[R$espece == esp & R$condition == cond, ]
    if (!nrow(s)) next

    pos <- s$Re_bas > 0            # strictement positif
    neg <- s$Re_haut < 0           # strictement negatif
    nul <- !pos & !neg             # contient zero

    if (any(pos) && any(neg))            signe <- "incompatible"
    else if (all(pos))                   signe <- "divergence, les 3"
    else if (all(neg))                   signe <- "retour a l'equilibre, les 3"
    else if (all(nul))                   signe <- "tous indiscernables de zero"
    else if (any(pos))                   signe <- "divergence, partiellement tranche"
    else                                 signe <- "retour a l'equilibre, partiellement tranche"

    bas <- max(s$Re_bas); haut <- min(s$Re_haut)
    vitesse <- if (bas <= haut) "commune" else "differente"

    log_msg(sprintf("   %-12s %-11s %-34s %-11s %s", cond, esp,
                    paste(sprintf("%+.4f", s$Re_ref), collapse = " "),
                    vitesse, signe))

    synth[[length(synth) + 1L]] <- data.frame(
      espece = esp, condition = cond, n_replicats = nrow(s),
      n_positifs = sum(pos), n_negatifs = sum(neg), n_nuls = sum(nul),
      vitesse_commune = (bas <= haut),
      Re_min = min(s$Re_ref), Re_max = max(s$Re_ref),
      conclusion = signe, stringsAsFactors = FALSE)
  }
}
SY <- do.call(rbind, synth)
write.csv(SY, file.path(D_TABLES, "dcm_bootstrap_synthese.csv"),
          row.names = FALSE)

log_msg("")
for (esp in unique(SY$espece)) {
  s <- SY[SY$espece == esp, ]
  if (nrow(s) < 2) next
  for (i in seq_len(nrow(s) - 1)) for (j in (i + 1):nrow(s)) {
    chevauche <- max(s$Re_min[i], s$Re_min[j]) <= min(s$Re_max[i], s$Re_max[j])
    if (chevauche && s$conclusion[i] != s$conclusion[j])
      log_msg("   ATTENTION : ", s$condition[i], " et ", s$condition[j],
              " (", esp, ") ont des estimations qui se recouvrent",
              " mais des verdicts differents.\n",
              "              La difference est de PRECISION, pas d'effet.",
              " Ne pas les opposer.")
  }
}

# --- figure ---
theme_ici <- if (exists("theme_Publication")) theme_Publication else
  function(...) theme_bw()

R$serie_f <- factor(R$serie, levels = rev(sort(unique(R$serie))))
p <- ggplot(R, aes(Re_median, serie_f, colour = condition)) +
  geom_vline(xintercept = 0, colour = "grey40") +
  geom_errorbar(aes(xmin = Re_bas, xmax = Re_haut), orientation = "y",
                width = 0.25, linewidth = 0.7) +
  geom_point(size = 2.2) +
  facet_wrap(~ espece, scales = "free_y") +
  labs(x = "Re(lambda_1) — mediane et intervalle de percentiles 95 %",
       y = NULL, title = "Incertitude sur la valeur propre dominante",
       subtitle = paste("Bootstrap sur les lignees,", B_BOOT, "tirages.",
                        "Un intervalle contenant zero signifie une",
                        "composition qui ne se reorganise pas.")) +
  theme_ici(base_size = 10)
suppressWarnings(ggsave(file.path(D_FIGURES, "dcm_bootstrap.pdf"), p,
                        width = 11, height = 7))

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
