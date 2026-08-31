# DCM : jacobiennes en fenêtres croissantes et valeurs propres.
# Portage de M. Gencel, 7_DCM/1_DCM.R.
# Référence : Gencel et al. (2025), Nature Communications.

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
D_DCM     <- file.path(dirname(D_TABLES), "dcm")
dir.create(D_DCM, recursive = TRUE, showWarnings = FALSE)

library(ggplot2)

# --- paramètres ---
DCM_MAX_CLUSTERS   <- 6      # rang de la covariance sur 7 points
DCM_MIN_CLUSTERS   <- 2
DCM_COND_MAX       <- 1e12   # au-dela, matrice numeriquement singuliere
DCM_COUVERTURE_MIN <- 0.50   # part minimale des lignees decrites

DCM_COHERENCE_REF  <- 0.80   # simple repere affiche dans le journal

DCM_MIN_MEMBRES    <- 8      # min_members, valeur de référence
DCM_LOESS_SPAN     <- 0.2    # span LOESS initial
DCM_RESOLUTION     <- 10     # points interpolés par jour
DCM_FENETRE_DEBUT  <- 3      # jours
DCM_FENETRE_PAS    <- 1      # jours
DCM_ECART_MAX      <- 1.0    # jours ; au-dela, point non soutenu

DCM_SERIES         <- NULL   # NULL = toutes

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

jacobiennes <- function(Z, DZ, spots) {
  lapply(spots, function(sp) {
    J <- sapply(seq_len(ncol(DZ)), function(i)
      sapply(seq_len(ncol(Z)), function(j)
        cov(DZ[seq_len(sp), i], Z[seq_len(sp), j])))
    dimnames(J) <- list(colnames(Z), colnames(Z)); J
  })
}

construire <- function(freq, temps, clust, h) {

  cl <- cutree(clust, h = h)
  taille <- table(cl)
  gardes <- as.integer(names(taille)[taille >= DCM_MIN_MEMBRES])
  if (length(gardes) < DCM_MIN_CLUSTERS) return(NULL)

  xx <- seq(min(temps), max(temps),
            length.out = (max(temps) - min(temps)) * DCM_RESOLUTION + 1)
  moy <- vapply(gardes, function(k) mean(freq[cl == k, ncol(freq)]), numeric(1))
  gardes <- gardes[order(-moy)]                # ordre de la référence

  zs <- list(); enps <- numeric(0); n_lign <- 0; membres <- integer(0)
  for (k in gardes) {
    idx <- which(cl == k)
    g <- data.frame(Time = rep(temps, each = length(idx)),
                    Frequency = as.numeric(freq[idx, , drop = FALSE]))
    fit <- tryCatch(adjust_span(g$Time, g$Frequency, DCM_LOESS_SPAN),
                    error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    zs[[length(zs) + 1L]] <- as.numeric(predict(fit, xx))
    enps <- c(enps, fit$enp); n_lign <- n_lign + length(idx)
    membres <- c(membres, length(idx))
  }
  Z <- do.call(cbind, zs)
  if (ncol(Z) < DCM_MIN_CLUSTERS || any(!is.finite(Z))) return(NULL)
  colnames(Z) <- paste0("C", seq_len(ncol(Z)))

  DZ <- apply(Z, 2, derivee, xx = xx)
  xd <- xx[-c(1, length(xx))]
  n_der <- nrow(DZ)

  spots <- seq(from = max(3, round(DCM_FENETRE_DEBUT * DCM_RESOLUTION)),
               to = n_der, by = max(1, round(DCM_FENETRE_PAS * DCM_RESOLUTION)))
  if (spots[length(spots)] != n_der) spots <- c(spots, n_der)

  J <- jacobiennes(Z, DZ, spots)
  Jf <- J[[length(J)]]

  list(Z = Z, DZ = DZ, xx = xx, xd = xd, spots = spots, J = J,
       cl = cl, gardes = gardes, membres = membres,
       n_clusters = ncol(Z), n_lignees = n_lign,
       enp_median = median(enps), rang = qr(Jf)$rank,
       cond = tryCatch(kappa(Jf), error = function(e) Inf))
}

# --- exécution ---
log_start("5_DCM_1 — jacobiennes et valeurs propres")

COH <- read.csv(file.path(D_TABLES, "doblin_coherence.csv"),
                stringsAsFactors = FALSE)
cles <- unique(COH$serie)
if (!is.null(DCM_SERIES)) cles <- intersect(DCM_SERIES, cles)

log_msg("filtres durs   : <= ", DCM_MAX_CLUSTERS, " clusters | cond(J) <= ",
        format(DCM_COND_MAX, scientific = TRUE), " | couverture >= ",
        100 * DCM_COUVERTURE_MIN, " %")
log_msg("rapporte seul  : coherence interne (repere ", DCM_COHERENCE_REF, ")")
log_msg("span de la LOESS : ", DCM_LOESS_SPAN,
        if (DCM_LOESS_SPAN != 0.2) "  [modifié]"
        else "  (valeur de référence)")

explor <- list(); bilan <- list(); dominantes <- list()

for (cle in cles) {

  log_msg(""); log_msg("   ", cle)

  f_rds <- file.path(D_DOBLIN, paste0(cle, "_hclust.rds"))
  f_csv <- file.path(D_DOBLIN, paste0(cle, "_filtered.csv"))
  if (!file.exists(f_rds) || !file.exists(f_csv)) next

  obj <- readRDS(f_rds)
  x <- read.csv(f_csv, check.names = FALSE, stringsAsFactors = FALSE)
  meta <- c("ID","mean","max","points","reads_total","points_hors_t0")
  freq <- as.matrix(x[, !(names(x) %in% meta), drop = FALSE])
  temps <- as.numeric(colnames(freq))
  n_total <- nrow(freq)

  s <- COH[COH$serie == cle & !COH$est_seuil_retenu, ]
  s <- s[s$n_clusters >= DCM_MIN_CLUSTERS & s$n_clusters <= DCM_MAX_CLUSTERS, ]
  if (!nrow(s)) { log_msg("      aucune hauteur donne 2 a ", DCM_MAX_CLUSTERS,
                          " clusters"); next }
  s <- s[order(s$n_clusters, -s$n_lignees), ]
  s <- s[!duplicated(s$n_clusters), ]

  log_msg(sprintf("      %-9s%-9s%-9s%-13s%-8s%-12s%s", "clusters", "hauteur",
                  "coherence", "lignees", "enp", "cond(J)", "admissible"))

  cands <- list()
  for (i in seq_len(nrow(s))) {
    d <- tryCatch(construire(freq, temps, obj$clust, s$hauteur[i]),
                  error = function(e) NULL)
    if (is.null(d)) next
    couv <- d$n_lignees / n_total
    ok <- d$cond <= DCM_COND_MAX && couv >= DCM_COUVERTURE_MIN
    log_msg(sprintf("      %-9d%-9.2f%-9.2f%-13s%-8.1f%-12.3g%s",
                    d$n_clusters, s$hauteur[i], s$r_median[i],
                    sprintf("%d (%.0f%%)", d$n_lignees, 100 * couv),
                    d$enp_median, d$cond,
                    if (ok) "oui" else
                      if (d$cond > DCM_COND_MAX) "non — singuliere"
                      else "non — couverture"))
    explor[[length(explor) + 1L]] <- data.frame(
      serie = cle, hauteur = s$hauteur[i], n_clusters = d$n_clusters,
      coherence = s$r_median[i], n_lignees = d$n_lignees, n_total = n_total,
      pct_lignees = round(100 * couv, 1), enp = round(d$enp_median, 2),
      rang = d$rang, cond = d$cond, admissible = ok, stringsAsFactors = FALSE)
    if (ok) cands[[length(cands) + 1L]] <- list(d = d, h = s$hauteur[i],
                                                coh = s$r_median[i], couv = couv)
  }

  if (!length(cands)) {
    log_msg("      aucune decoupe admissible")
    bilan[[length(bilan) + 1L]] <- data.frame(
      serie = cle, hauteur = NA_real_, n_clusters = NA_integer_,
      coherence = NA_real_, n_lignees = NA_integer_, n_total = n_total,
      pct_lignees = NA_real_, enp = NA_real_, rang = NA_integer_,
      cond = NA_real_, pct_non_soutenu = NA_real_,
      statut = "aucune decoupe admissible", stringsAsFactors = FALSE)
    next
  }

  ord <- order(-vapply(cands, function(z) z$d$n_clusters, numeric(1)),
               -vapply(cands, function(z) z$couv, numeric(1)))
  ch <- cands[[ord[1]]]; d <- ch$d

  ecart <- vapply(d$xd, function(t) min(abs(t - temps)), numeric(1))
  non_soutenu <- ecart > DCM_ECART_MAX

  log_msg(sprintf("      RETENU : %d clusters | hauteur %.2f | coherence %.2f%s | %.0f %% des lignees | cond %.3g",
                  d$n_clusters, ch$h, ch$coh,
                  if (ch$coh < DCM_COHERENCE_REF) " (sous le repere)" else "",
                  100 * ch$couv, d$cond))
  log_msg(sprintf("      %.0f %% des points de derivee ne sont pas soutenus par une observation",
                  100 * mean(non_soutenu)))

  saveRDS(list(J = d$J, spots = d$spots, xd = d$xd, Z = d$Z, DZ = d$DZ,
               hauteur = ch$h, coherence = ch$coh, non_soutenu = non_soutenu,
               n_lignees = d$n_lignees, n_total = n_total),
          file.path(D_DCM, paste0(cle, "_jacobiennes.rds")))

  eg <- lapply(seq_along(d$J), function(k) {
    e <- eigen(d$J[[k]], symmetric = FALSE)$values
    o <- order(-Mod(e))
    data.frame(fenetre = k, jour_fin = d$xd[d$spots[k]],
               rang = qr(d$J[[k]])$rank,
               cond = tryCatch(kappa(d$J[[k]]), error = function(e) NA_real_),
               n_obs_reelles = sum(temps <= d$xd[d$spots[k]]),
               pct_non_soutenu = 100 * mean(non_soutenu[seq_len(d$spots[k])]),
               indice = seq_along(e), Re = Re(e[o]), Im = Im(e[o]),
               Mod = Mod(e[o]), stringsAsFactors = FALSE)
  })
  EG <- do.call(rbind, eg); EG$serie <- cle
  write.csv(EG, file.path(D_DCM, paste0(cle, "_eigen.csv")), row.names = FALSE)

  log_msg(sprintf("      %-8s%-9s%-7s%-12s%-13s%s", "fenetre", "jour", "rang",
                  "obs.reelles", "% non sout.", "lambda_1 (Re, Im)"))
  for (k in seq_along(d$J)) {
    e1 <- EG[EG$fenetre == k & EG$indice == 1, ]
    log_msg(sprintf("      %-8d%-9.1f%-7d%-12d%-13.0f%.3g  %+.3g i",
                    k, e1$jour_fin, e1$rang, e1$n_obs_reelles,
                    e1$pct_non_soutenu, e1$Re, e1$Im))
  }

  bilan[[length(bilan) + 1L]] <- data.frame(
    serie = cle, hauteur = ch$h, n_clusters = d$n_clusters,
    coherence = ch$coh, n_lignees = d$n_lignees, n_total = n_total,
    pct_lignees = round(100 * ch$couv, 1), enp = round(d$enp_median, 2),
    rang = d$rang, cond = d$cond,
    pct_non_soutenu = round(100 * mean(non_soutenu), 1),
    statut = "ok", stringsAsFactors = FALSE)

  dd <- EG[EG$indice == 1, ]
  dd$condition <- sub("_R[0-9]+$", "", sub("__.*$", "", cle))
  dd$espece <- sub("^.*__", "", cle)
  dd$pct_lignees <- round(100 * ch$couv, 1)
  dominantes[[length(dominantes) + 1L]] <- dd

  theme_ici <- if (exists("theme_Publication")) theme_Publication else
    function(...) theme_bw()

  EG$idx <- factor(EG$indice)
  p1 <- ggplot(EG, aes(Re, Im, colour = idx, group = idx)) +
    geom_vline(xintercept = 0, colour = "grey60") +
    geom_hline(yintercept = 0, colour = "grey60") +
    geom_path(alpha = 0.6, arrow = arrow(length = unit(0.12, "cm"),
                                         type = "closed")) +
    geom_point(aes(size = jour_fin), alpha = 0.7) +
    scale_size_continuous(range = c(1, 3.5), name = "jour") +
    labs(x = "Re(lambda)", y = "Im(lambda)", colour = "lambda",
         title = paste0(cle, " — evolution des valeurs propres"),
         subtitle = sprintf("%d clusters | %.0f %% des lignees | coherence %.2f | cond %.2g",
                            d$n_clusters, 100 * ch$couv, ch$coh, d$cond)) +
    theme_ici(base_size = 10)
  suppressWarnings(ggsave(file.path(D_DCM,
    paste0(cle, "_eigen_plan_complexe.pdf")), p1, width = 8, height = 6.5))

  CO <- do.call(rbind, lapply(seq_len(ncol(d$Z)), function(k)
    data.frame(cluster = k, time = d$xx, z = d$Z[, k],
               soutenu = vapply(d$xx, function(t) min(abs(t - temps)),
                                numeric(1)) <= DCM_ECART_MAX)))
  p2 <- ggplot(CO, aes(time, 10^z, colour = factor(cluster))) +
    geom_line(linewidth = 1) +
    geom_point(data = CO[!CO$soutenu, ], size = 0.35, colour = "grey55") +
    geom_vline(xintercept = temps, linetype = "dotted", colour = "grey70") +
    scale_y_log10() + scale_x_continuous(breaks = temps) +
    labs(x = "jour", y = "frequence du comportement", colour = "cluster",
         title = paste0(cle, " — comportements retenus pour le DCM"),
         subtitle = paste("Pointilles : points observes.",
                          "Gris : interpolation non soutenue.")) +
    theme_ici(base_size = 10)
  suppressWarnings(ggsave(file.path(D_DCM,
    paste0(cle, "_trajectoires_clusters.pdf")), p2, width = 9, height = 6))
}

# --- bilan ---
EX <- do.call(rbind, explor)
write.csv(EX, file.path(D_TABLES, "dcm_explorations.csv"), row.names = FALSE)
B  <- do.call(rbind, bilan)
write.csv(B, file.path(D_TABLES, "dcm_bilan.csv"), row.names = FALSE)
.f <- function(v, fmt) ifelse(is.na(v), "—", sprintf(fmt, v))

log_msg("")
log_msg("BILAN — découpe retenue par série")
log_msg(sprintf("   %-26s %5s %6s %9s %14s %6s %10s", "serie", "clus.",
                "haut.", "coherence", "lignees", "enp", "cond(J)"))
for (i in seq_len(nrow(B)))
  log_msg(sprintf("   %-26s %5s %6s %9s %14s %6s %10s", B$serie[i],
                  .f(B$n_clusters[i], "%d"), .f(B$hauteur[i], "%.2f"),
                  .f(B$coherence[i], "%.2f"),
                  if (is.na(B$n_lignees[i])) "—" else
                    sprintf("%d (%.0f%%)", B$n_lignees[i], B$pct_lignees[i]),
                  .f(B$enp[i], "%.1f"), .f(B$cond[i], "%.2g")))

sous_ref <- B$serie[!is.na(B$coherence) & B$coherence < DCM_COHERENCE_REF]
if (length(sous_ref)) {
  log_msg("")
  log_msg("   Cohérence sous le repère de ", DCM_COHERENCE_REF, " : ",
          paste(sous_ref, collapse = ", "))
  log_msg("   Ce n'est pas disqualifiant — la correlation entre paires tirees")
  log_msg("   au hasard vaut 0,37 a 0,57 chez Lac_Co E. coli — mais ces")
  log_msg("   series doivent etre signalees comme telles dans le memoire.")
}

if (length(dominantes)) {
  D <- do.call(rbind, dominantes)
  write.csv(D, file.path(D_TABLES, "dcm_eigen_dominante.csv"),
            row.names = FALSE)

  log_msg("")
  log_msg("VALEUR PROPRE DOMINANTE À LA DERNIÈRE FENÊTRE")
  log_msg(sprintf("   %-26s %10s %10s %10s %8s  %s", "serie", "Re", "Im",
                  "module", "% lign.", "lecture"))
  for (cle in unique(D$serie)) {
    s <- D[D$serie == cle, ]; s <- s[which.max(s$jour_fin), ]
    lect <- if (s$Re < 0) "stable" else "divergent"
    if (abs(s$Im) > 1e-8) lect <- paste(lect, "+ oscillant")
    log_msg(sprintf("   %-26s %10.3g %10.3g %10.3g %7.0f%%  %s", cle,
                    s$Re, s$Im, s$Mod, s$pct_lignees, lect))
  }

  theme_ici <- if (exists("theme_Publication")) theme_Publication else
    function(...) theme_bw()
  p <- ggplot(D, aes(jour_fin, Re, colour = condition, group = serie)) +
    geom_hline(yintercept = 0, colour = "grey50") +
    geom_line(linewidth = 0.8) + geom_point(size = 1.4) +
    facet_wrap(~ espece, scales = "free_y") +
    labs(x = "fin de la fenetre (jour)", y = "Re(lambda_1)",
         title = "Stabilite dynamique au cours du temps",
         subtitle = "Sous zero : retour a l'equilibre. Au-dessus : divergence.") +
    theme_ici(base_size = 10)
  suppressWarnings(ggsave(file.path(D_FIGURES,
    "dcm_valeur_propre_dominante.pdf"), p, width = 11, height = 6))

  p2 <- ggplot(D, aes(jour_fin, Mod, colour = condition, group = serie)) +
    geom_line(linewidth = 0.8) + geom_point(size = 1.4) +
    facet_wrap(~ espece) + scale_y_log10() +
    labs(x = "fin de la fenetre (jour)", y = "|lambda_1| (echelle log)",
         title = "Vitesse de la dynamique",
         subtitle = paste("Rappel du module 5_DCM/2 : le signe est stable,",
                          "le module varie souvent d'un facteur > 2.")) +
    theme_ici(base_size = 10)
  suppressWarnings(ggsave(file.path(D_FIGURES, "dcm_module_dominant.pdf"), p2,
                          width = 11, height = 6))
}

log_msg("")
log_msg("   Toutes les decoupes essayees sont dans dcm_explorations.csv,")
log_msg("   avec la raison du rejet quand il y en a une.")
log_msg("")
log_msg("sorties : ", D_DCM)

if (exists("log_end")) {
  ok <- tryCatch({ log_end(T_MODULE); TRUE }, error = function(e) FALSE)
  if (!ok) tryCatch(log_end(), error = function(e)
    log_msg("terminé en ",
            round(difftime(Sys.time(), T_MODULE, units = "secs")), " s"))
} else {
  log_msg("terminé en ",
          round(difftime(Sys.time(), T_MODULE, units = "secs")), " s")
}
