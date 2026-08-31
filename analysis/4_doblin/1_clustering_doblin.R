# Doblin, étape 1 : filtrage, classification hiérarchique, choix du seuil.
# Portage de M. Gencel, 4_clustering_doblin/1_clustering_barcodes2.R.
# Référence : Gencel, Gagné-Leroux & Serohijos (2025), Bioinformatics.

T_MODULE <- Sys.time()

if (!exists("log_msg"))   log_msg   <- function(...) cat(..., "\n", sep = "")
if (!exists("log_start")) log_start <- function(x) log_msg("\n=== ", x, " ===")

.dir <- function(nom, defaut) {
  if (exists(nom)) get(nom) else {
    dir.create(defaut, recursive = TRUE, showWarnings = FALSE); defaut
  }
}
D_TABLES  <- .dir("DIR_TABLES",  file.path("results", "tables"))
D_INTERIM <- .dir("DIR_INTERIM", file.path("results", "interim"))
D_DOBLIN  <- file.path(dirname(D_TABLES), "doblin")
dir.create(D_DOBLIN, recursive = TRUE, showWarnings = FALSE)

if (!exists("IMPORT")) {
  chemin <- file.path(D_INTERIM, "01_import.rds")
  if (!file.exists(chemin))
    stop("IMPORT introuvable. Lancer d'abord 1_intersection/1_importReshape.R")
  IMPORT <- readRDS(chemin)
}
SERIES <- if (is.list(IMPORT) && !is.null(IMPORT$brut)) IMPORT$brut else IMPORT

# --- paramètres ---
DOBLIN_ANCRER_T0    <- TRUE
DOBLIN_MIN_READS    <- 2       # lectures min. pour declarer un point present
DOBLIN_MIN_POINTS   <- 4       # points persistants min. (cf. ecart 2)
DOBLIN_SEUIL_FREQ   <- 1e-5    # second filtre de fréquence
DOBLIN_MIN_MEMBRES  <- 8       # min_members
DOBLIN_FREQ_PETITS  <- 1e-3    # min_freq_ignored_clusters
DOBLIN_LOESS_SPAN   <- 0.2     # span initial
DOBLIN_PAS_CUTOFF   <- 0.01    # pas de découpe
DOBLIN_MAX_LIGNEES  <- 12000   # garde-fou memoire (12000 -> ~1,1 Go)

DOBLIN_SKIP_EXISTANT <- TRUE   # sauter les series deja traitees
DOBLIN_SERIES        <- NULL   # NULL = toutes ; sinon vecteur de noms

# --- fonctions ---
adjust_span <- function(x, y, span) {
  if (any(is.nan(x)) || any(is.infinite(x)) ||
      any(is.nan(y)) || any(is.infinite(y)))
    stop("valeurs NaN ou Inf dans x ou y (adjust_span)")

  fit <- suppressWarnings(loess(log10(y + 1e-7) ~ x, span = span))

  composants <- c("enp", "s", "one.delta", "two.delta", "trace.hat",
                  "divisor", "robust", "pars", "kd")
  if (any(is.na(fit[composants])) || inherits(fit, "warning")) {
    if (span < 1) adjust_span(x, y, span + 0.1)
    else stop("echec d'ajustement du span")
  } else fit
}

filterData <- function(input_df, nom_sortie) {

  large <- reshape2::dcast(input_df, ID ~ Time, value.var = "Reads")
  m <- as.matrix(large[, -1, drop = FALSE])
  m[is.na(m)] <- 0

  freq <- sweep(m, 2, colSums(m, na.rm = TRUE), `/`)
  freq[is.na(freq)] <- 0

  mat <- as.data.frame(freq)
  mat$ID   <- large$ID
  mat$mean <- rowMeans(freq)
  mat$max  <- apply(freq, 1, max)

  mat$points <- rowSums(m >= DOBLIN_MIN_READS)
  mat$reads_total <- rowSums(m)

  col_t0 <- which(colnames(m) == "0")
  mat$points_hors_t0 <- if (length(col_t0))
    rowSums(m[, -col_t0, drop = FALSE] >= DOBLIN_MIN_READS) else mat$points

  readr::write_csv(mat, file.path(D_DOBLIN,
                   paste0(nom_sortie, "_unfiltered.csv")))

  garde <- mat$points >= DOBLIN_MIN_POINTS & mat$mean >= DOBLIN_SEUIL_FREQ
  sel <- mat[garde, ]
  sel$points_hors_t0 <- NULL

  attr(sel, "bilan") <- data.frame(
    serie         = nom_sortie,
    n_total       = nrow(mat),
    n_persist     = sum(mat$points >= DOBLIN_MIN_POINTS),
    n_freq        = sum(mat$mean >= DOBLIN_SEUIL_FREQ),
    n_retenu      = nrow(sel),
    n_si_3sur6    = sum(mat$points_hors_t0 >= 3 & mat$mean >= DOBLIN_SEUIL_FREQ),
    n_si_4sur6    = sum(mat$points_hors_t0 >= 4 & mat$mean >= DOBLIN_SEUIL_FREQ),
    reads_median  = if (nrow(sel)) median(sel$reads_total) else NA_real_,
    stringsAsFactors = FALSE)

  if (nrow(sel) > 0)
    readr::write_csv(sel, file.path(D_DOBLIN,
                     paste0(nom_sortie, "_filtered.csv")))
  sel
}

perform_hierarchical_clustering <- function(filtered_data, nom_sortie,
                                            agglomeration_method = "average",
                                            similarity_metric = "pearson",
                                            missing_values = "pairwise.complete.obs") {

  meta <- c("ID", "mean", "max", "points", "reads_total", "points_hors_t0")
  d <- filtered_data[, !(colnames(filtered_data) %in% meta), drop = FALSE]
  d[d == 0] <- NA

  n <- nrow(d)
  log_msg(sprintf("      %d lignees | matrice de distance %.2f Go",
                  n, 8 * n^2 / 1024^3))
  if (n > DOBLIN_MAX_LIGNEES)
    stop("trop de lignees (", n, " > ", DOBLIN_MAX_LIGNEES,
         "). Durcir DOBLIN_MIN_POINTS/DOBLIN_MIN_READS, ou relever le plafond.")
  if (n < 3) { log_msg("      trop peu de lignees"); return(NULL) }

  mat <- log10(as.matrix(d))
  distmat <- 1 - stats::cor(t(mat), use = missing_values,
                            method = similarity_metric)

  n_bad <- sum(!is.finite(distmat))
  if (n_bad > 0) {
    pct <- 100 * n_bad / length(distmat)
    dmax <- max(distmat[is.finite(distmat)])
    log_msg(sprintf("      %s paires sans recouvrement (%.4f %%) -> distance %.3f",
                    format(n_bad / 2, big.mark = " "), pct, dmax))
    if (pct > 5)
      stop("plus de 5 % des paires sans recouvrement : durcir ",
           "DOBLIN_MIN_POINTS plutot que de combler.")
    distmat[!is.finite(distmat)] <- dmax
  }

  clust <- stats::hclust(stats::as.dist(distmat), method = agglomeration_method)
  rm(distmat); gc(verbose = FALSE)

  saveRDS(list(clust = clust, ids = filtered_data$ID, n = n,
               n_paires_comblees = n_bad / 2),
          file.path(D_DOBLIN, paste0(nom_sortie, "_hclust.rds")))

  hauteurs <- seq(from = 0.1, to = max(clust$height), by = DOBLIN_PAS_CUTOFF)
  do.call(cbind, lapply(hauteurs, function(h) {
    x <- as.data.frame(cutree(clust, h = h)); names(x) <- h; x }))
}

filterHC <- function(series_filtered, clusters, n_members, nom_sortie) {

  nRank <- nrow(clusters)
  clusters$rank <- seq_len(nRank)
  clusters_long <- reshape2::melt(clusters, id.vars = "rank")
  colnames(clusters_long) <- c("rank", "cutoff", "cluster")

  series_filtered$points <- NULL
  series_filtered$max <- NULL
  series_filtered$reads_total <- NULL
  series_filtered$rank <- seq_len(nRank)

  series_long <- reshape2::melt(series_filtered,
                                id.vars = c("ID", "rank", "mean"),
                                variable.name = "Time",
                                value.name = "Frequency")

  sr <- merge(series_long, clusters_long, by = "rank", all = TRUE)
  sr$Time   <- as.numeric(as.character(sr$Time))
  sr$cutoff <- as.numeric(as.character(sr$cutoff))

  gros <- sr %>% dplyr::group_by(cluster, cutoff) %>%
    dplyr::filter(length(unique(ID)) >= n_members) %>% dplyr::ungroup()
  out <- gros

  if (nrow(gros) != nrow(sr)) {
    petits <- sr %>% dplyr::group_by(cluster, cutoff) %>%
      dplyr::filter(length(unique(ID)) < n_members) %>%
      dplyr::mutate(mean_freq = mean(Frequency)) %>%
      dplyr::filter(mean_freq >= DOBLIN_FREQ_PETITS) %>%
      dplyr::ungroup()
    petits$mean_freq <- NULL
    out <- rbind(gros, petits)
  }

  readr::write_csv(out, file.path(D_DOBLIN,
                   paste0(nom_sortie, "_all_clustered_lineages.csv")))
  as.data.frame(out)
}

melt_dist <- function(dist) {
  d <- as.matrix(dist)
  nm <- rownames(d); if (is.null(nm)) nm <- as.character(seq_len(nrow(d)))
  idx <- which(lower.tri(d), arr.ind = TRUE)
  data.frame(iso1 = nm[idx[, 1]], iso2 = nm[idx[, 2]],
             dist = d[idx], stringsAsFactors = FALSE)
}

applyLOESS <- function(cf) {

  dernier <- cf[cf$Time == max(cf$Time), ]
  agg <- aggregate(Frequency ~ cluster + cutoff, data = dernier, FUN = mean)
  names(agg)[3] <- "average"
  agg <- agg[order(agg$cutoff, -agg$average), ]
  agg$cluster2 <- as.integer(ave(agg$average, agg$cutoff,
                                 FUN = function(x) seq_along(x)))

  cf <- merge(cf, agg[, c("cluster", "cutoff", "cluster2")],
              by = c("cluster", "cutoff"))
  cf$cluster <- cf$cluster2

  max.range <- max(cf$Time) - min(cf$Time)
  xx <- seq(from = min(cf$Time), to = max(cf$Time),
            length.out = (max.range * 10) + 1)

  grp <- split(cf, list(cf$cluster, cf$cutoff), drop = TRUE)
  res <- lapply(grp, function(g) {
    fit <- tryCatch(adjust_span(g$Time, g$Frequency, DOBLIN_LOESS_SPAN),
                    error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    data.frame(cluster = g$cluster[1], cutoff = g$cutoff[1],
               time = xx, model = as.numeric(predict(fit, xx)),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, res)
}

plotHCQuantification <- function(clusters_filtered, nom_sortie) {

  cd <- applyLOESS(clusters_filtered)
  if (is.null(cd) || !nrow(cd)) {
    log_msg("      LOESS impossible sur cette serie"); return(NULL) }

  res <- lapply(split(cd, cd$cutoff), function(x) {
    w <- reshape2::dcast(x, time ~ cluster, value.var = "model")
    m <- as.matrix(w[, -1, drop = FALSE])
    if (ncol(m) < 2 || any(!is.finite(m))) return(NULL)
    dp <- melt_dist(stats::dist(t(m), method = "euclidean"))
    data.frame(cutoff = x$cutoff[1], dist_small = min(dp$dist),
               cluster = ncol(m), stringsAsFactors = FALSE)
  })
  sd_df <- do.call(rbind, res)
  if (is.null(sd_df) || nrow(sd_df) < 2) {
    log_msg("      quantification impossible (moins de 2 clusters partout)")
    return(NULL)
  }
  sd_df <- sd_df[order(sd_df$cutoff), ]
  readr::write_csv(sd_df, file.path(D_DOBLIN,
                   paste0(nom_sortie, "_threshold_selection.csv")))

  ech <- max(sd_df$dist_small) / max(sd_df$cluster)
  ecart <- sd_df$dist_small - sd_df$cluster * ech
  croise <- which(diff(sign(ecart)) != 0)
  seuil_auto <- if (length(croise)) sd_df$cutoff[croise[1]] else
    sd_df$cutoff[which.min(abs(ecart))]
  n_cl <- sd_df$cluster[which.min(abs(sd_df$cutoff - seuil_auto))]

  if (requireNamespace("ggplot2", quietly = TRUE)) {
    library(ggplot2)
    theme_ici <- if (exists("theme_Publication")) theme_Publication else
      function(...) theme_bw()
    p <- ggplot(sd_df, aes(cutoff, dist_small)) +
      geom_line(colour = "black", linewidth = 1.4) +
      geom_line(aes(y = cluster * ech), colour = "#56B4E9", linewidth = 1.1) +
      geom_vline(xintercept = seuil_auto, linetype = "dashed",
                 colour = "#D55E00") +
      scale_y_continuous(sec.axis = sec_axis(~ . / ech,
                                             name = "nombre de clusters")) +
      scale_x_reverse() +
      labs(x = "seuil de decoupe", y = "plus petite distance inter-clusters",
           title = nom_sortie,
           subtitle = paste0("noir : distance | bleu : nombre de clusters | ",
                             "tirets : croisement calcule = ", seuil_auto,
                             " (", n_cl, " clusters)")) +
      theme_ici(base_size = 11)
    suppressWarnings(ggsave(file.path(D_DOBLIN,
                     paste0(nom_sortie, "_threshold_selection.pdf")),
                     p, width = 9, height = 7))
  }

  log_msg(sprintf("      croisement calcule : %.2f  (%d clusters)",
                  seuil_auto, n_cl))
  data.frame(serie = nom_sortie, seuil_auto = seuil_auto,
             n_clusters = n_cl, stringsAsFactors = FALSE)
}

# --- exécution ---
for (p in c("readr", "reshape2", "dplyr"))
  if (!requireNamespace(p, quietly = TRUE)) stop("package manquant : ", p)
suppressPackageStartupMessages({ library(dplyr); library(reshape2) })

log_start("4_doblin_1 — classification hiérarchique")
log_msg("presence : >= ", DOBLIN_MIN_READS, " lectures | persistance : >= ",
        DOBLIN_MIN_POINTS, "/7 points | ancrage T0 : ", DOBLIN_ANCRER_T0)
log_msg("plafond : ", DOBLIN_MAX_LIGNEES, " lignees | reprise selective : ",
        DOBLIN_SKIP_EXISTANT)

cles <- if (is.null(DOBLIN_SERIES)) names(SERIES) else
  intersect(DOBLIN_SERIES, names(SERIES))

if (DOBLIN_SKIP_EXISTANT) {
  deja <- basename(Sys.glob(file.path(D_DOBLIN, "*_threshold_selection.csv")))
  deja <- sub("_threshold_selection\\.csv$", "", deja)
  saute <- intersect(cles, deja)
  cles  <- setdiff(cles, deja)
  if (length(saute))
    log_msg(length(saute), " series deja traitees, sautees | ",
            length(cles), " a traiter")
}

bilan <- list(); seuils <- list()

for (cle in cles) {

  log_msg(""); log_msg("   ", cle)

  d <- SERIES[[cle]]
  d$Time  <- as.numeric(as.character(d$Time))
  d$ID    <- as.character(d$ID)
  d$Reads <- as.numeric(d$Reads)
  d <- d[d$Reads > 0, ]

  if (DOBLIN_ANCRER_T0) {
    n_avant <- sum(d$Reads)
    d <- d[d$ID %in% unique(d$ID[d$Time == 0]), ]
    log_msg(sprintf("      ancrage T0 : %.1f %% des lectures conservees",
                    100 * sum(d$Reads) / n_avant))
  }
  if (!nrow(d)) { log_msg("      serie vide"); next }

  filtre <- filterData(d, cle)
  b <- attr(filtre, "bilan")
  bilan[[length(bilan) + 1L]] <- b

  log_msg(sprintf("      %d lignees -> %d persistantes -> %d retenues",
                  b$n_total, b$n_persist, b$n_retenu))
  log_msg(sprintf("      (hors T0 : %d avec 3/6 points, %d avec 4/6)",
                  b$n_si_3sur6, b$n_si_4sur6))

  if (nrow(filtre) < 3) { log_msg("      trop peu de lignees retenues"); next }

  hc <- tryCatch(perform_hierarchical_clustering(filtre, cle),
                 error = function(e) {
                   log_msg("      ECHEC clustering : ", conditionMessage(e)); NULL })
  if (is.null(hc)) next

  cf <- tryCatch(filterHC(filtre, hc, DOBLIN_MIN_MEMBRES, cle),
                 error = function(e) {
                   log_msg("      ECHEC filterHC : ", conditionMessage(e)); NULL })
  rm(hc); gc(verbose = FALSE)
  if (is.null(cf) || !nrow(cf)) { log_msg("      aucun cluster retenu"); next }

  s <- tryCatch(plotHCQuantification(cf, cle),
                error = function(e) {
                  log_msg("      ECHEC quantification : ", conditionMessage(e)); NULL })
  if (!is.null(s)) seuils[[length(seuils) + 1L]] <- s
  rm(cf); gc(verbose = FALSE)
}

# --- bilan ---
.fusionner <- function(nouveau, chemin) {
  if (is.null(nouveau) || !nrow(nouveau)) {
    if (file.exists(chemin)) return(read.csv(chemin, stringsAsFactors = FALSE))
    return(NULL)
  }
  if (file.exists(chemin)) {
    ancien <- read.csv(chemin, stringsAsFactors = FALSE)
    ancien <- ancien[!(ancien$serie %in% nouveau$serie), , drop = FALSE]
    nouveau <- rbind(ancien, nouveau)
  }
  nouveau <- nouveau[order(nouveau$serie), ]
  write.csv(nouveau, chemin, row.names = FALSE)
  nouveau
}

BILAN <- .fusionner(do.call(rbind, bilan),
                    file.path(D_TABLES, "doblin_filtrage_bilan.csv"))
S     <- .fusionner(do.call(rbind, seuils),
                    file.path(D_TABLES, "doblin_seuils_proposes.csv"))

if (!is.null(BILAN)) {
  log_msg("")
  log_msg("BILAN DU FILTRAGE (toutes series)")
  log_msg(sprintf("   %-26s%9s%10s%10s%9s%9s%12s", "serie", "total", "persist.",
                  "retenu", "3/6", "4/6", "reads med."))
  for (i in seq_len(nrow(BILAN)))
    log_msg(sprintf("   %-26s%9s%10s%10s%9s%9s%12s", BILAN$serie[i],
                    format(BILAN$n_total[i], big.mark = " "),
                    format(BILAN$n_persist[i], big.mark = " "),
                    format(BILAN$n_retenu[i], big.mark = " "),
                    format(BILAN$n_si_3sur6[i], big.mark = " "),
                    format(BILAN$n_si_4sur6[i], big.mark = " "),
                    format(round(BILAN$reads_median[i]), big.mark = " ")))
}

if (!is.null(S)) {
  log_msg("")
  log_msg("SEUILS DE DÉCOUPE PROPOSÉS (", nrow(S), " series)")
  log_msg(sprintf("   %-26s%8s%12s", "serie", "seuil", "n clusters"))
  for (i in seq_len(nrow(S)))
    log_msg(sprintf("   %-26s%8.2f%12d", S$serie[i], S$seuil_auto[i],
                    S$n_clusters[i]))
  log_msg("")
  log_msg("   SUGGESTIONS. Les seuils varient de serie en serie : les")
  log_msg("   nombres de clusters ne sont pas comparables entre conditions")
  log_msg("   tant qu'un seuil commun par espece n'a pas ete fixe.")
}

log_msg(""); log_msg("sorties : ", D_DOBLIN)

if (exists("log_end")) {
  ok <- tryCatch({ log_end(T_MODULE); TRUE }, error = function(e) FALSE)
  if (!ok) tryCatch(log_end(), error = function(e)
    log_msg("terminé en ",
            round(difftime(Sys.time(), T_MODULE, units = "secs")), " s"))
} else {
  log_msg("terminé en ",
          round(difftime(Sys.time(), T_MODULE, units = "secs")), " s")
}
