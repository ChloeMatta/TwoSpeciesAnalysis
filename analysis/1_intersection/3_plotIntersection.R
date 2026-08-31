# Recouvrements de lignées : entre réplicats, puis entre conditions (UpSet).
# Adapté de L. Gauthier et M. Gencel, 1_intersection/3_plotIntersection.R.

if (!exists("RECOUVREMENTS")) {
  chemin <- file.path(DIR_INTERIM, "02_intersection.rds")
  if (file.exists(chemin)) {
    .tmp <- readRDS(chemin)
    TOPS            <- .tmp$tops
    ENSEMBLES_RANG  <- .tmp$ensembles_rang
    ENSEMBLES_SEUIL <- .tmp$ensembles_seuil
    ENSEMBLES_POST  <- .tmp$ensembles_post
    RECOUVREMENTS   <- .tmp$recouvrements
    rm(.tmp)
  } else {
    stop("Charger d'abord 1_intersection/2_calculateIntersection.R")
  }
}

log_start("3_plotIntersection")

dir.create(file.path(DIR_FIGURES, "intersection"),
           recursive = TRUE, showWarnings = FALSE)

if (!exists("ENSEMBLE_PRINCIPAL")) ENSEMBLE_PRINCIPAL <- "seuil_post"

JEUX <- list()
JEUX[[paste0("rang_", CRITERE_INTERSECT)]] <- ENSEMBLES_RANG
JEUX[["seuil_doblin"]]                     <- ENSEMBLES_SEUIL
JEUX[["seuil_post"]]                       <- ENSEMBLES_POST

JEUX <- JEUX[!vapply(JEUX, is.null, logical(1))]

assert(ENSEMBLE_PRINCIPAL %in% names(JEUX),
       paste0("ENSEMBLE_PRINCIPAL = '", ENSEMBLE_PRINCIPAL,
              "' absent des ensembles disponibles : ",
              paste(names(JEUX), collapse = ", ")))

log_msg("critère : ", CRITERE_INTERSECT, "  |  taille : ",
        format(N_INTERSECT, big.mark = " "))
log_msg("ensembles : ", paste(names(JEUX), collapse = ", "))
log_msg("ensemble principal : ", ENSEMBLE_PRINCIPAL)

# --- UpSet entre réplicats d'une condition ---

upsetReplicats <- function(lst, couleur, y_max) {
  if (length(lst) < 2) return(NULL)
  UpSetR::upset(
    UpSetR::fromList(lst),
    order.by            = "freq",
    point.size          = 3,
    line.size           = 1.1,
    set_size.show       = FALSE,
    mainbar.y.label     = "Lignées propres à l'intersection",
    sets.x.label        = "Lignées par réplicat",
    matrix.dot.alpha    = 0.25,
    empty.intersections = TRUE,
    text.scale          = 1.3,
    main.bar.color      = couleur,
    sets.bar.color      = couleur,
    mainbar.y.max       = y_max
  )
}

for (nom_jeu in names(JEUX)) {

  ens <- JEUX[[nom_jeu]]

  log_msg("")
  log_msg("ENSEMBLE : ", nom_jeu)

  for (grp in names(ens)) {

    lst <- ens[[grp]]
    if (length(lst) < 2 || any(lengths(lst) == 0)) next

    comb   <- sub("__.*$", "", grp)
    espece <- sub("^.*__", "", grp)
    cond   <- sub("_.*$", "", comb)
    couleur <- if (cond %in% names(condition.colors))
      condition.colors[[cond]] else "#333333"

    fichier <- file.path(DIR_FIGURES, "intersection",
                         paste0("upset_", nom_jeu, "_", grp, ".pdf"))

    pdf(fichier, width = 9, height = 6)
    print(upsetReplicats(lst, couleur, max(lengths(lst))))
    grid::grid.text(paste0(CONDITION_LABELS[[cond]], " - ",
                           ESPECES_LABELS[[espece]]),
                    x = 0.65, y = 0.96, gp = grid::gpar(fontsize = 12))
    dev.off()

    commun <- length(Reduce(intersect, lst))
    total  <- length(Reduce(union, lst))
    log_msg("  ", sprintf("%-24s", grp),
            " tailles ", paste(format(lengths(lst), big.mark = " "), collapse = "/"),
            "  |  communes aux ", length(lst), " : ",
            format(commun, big.mark = " "), " sur ",
            format(total, big.mark = " "), " (",
            round(100 * commun / total, 1), " %)")
  }
}

# --- UpSet entre conditions ---

ens_principal <- JEUX[[ENSEMBLE_PRINCIPAL]]

for (espece in ESPECES) {

  cles <- grep(paste0("__", espece, "$"), names(ens_principal), value = TRUE)
  if (length(cles) < 2) next

  pools <- lapply(cles, function(k) unique(unlist(ens_principal[[k]])))
  names(pools) <- sub(paste0("__", espece, "$"), "", cles)

  fichier <- file.path(DIR_FIGURES, "intersection",
                       paste0("upset_conditions_", espece, ".pdf"))

  pdf(fichier, width = 11, height = 7)
  print(UpSetR::upset(
    UpSetR::fromList(pools),
    order.by            = "freq",
    nsets               = length(pools),
    nintersects         = 20,
    point.size          = 3,
    line.size           = 1,
    set_size.show       = FALSE,
    mainbar.y.label     = "Lignées propres à l'intersection",
    sets.x.label        = "Lignées par condition",
    matrix.dot.alpha    = 0.25,
    empty.intersections = TRUE,
    text.scale          = 1.1))
  grid::grid.text(paste0(ESPECES_LABELS[[espece]], " - ", ENSEMBLE_PRINCIPAL),
                  x = 0.65, y = 0.96, gp = grid::gpar(fontsize = 13))
  dev.off()

  log_msg("  conditions / ", espece, " : ",
          format(length(unique(unlist(pools))), big.mark = " "),
          " lignées distinctes au total")
}

# --- le même contenu, en chiffres ---
recouvrementsConditions <- function(ens, etiquette) {
  res <- list()
  for (espece in ESPECES) {
    cles <- grep(paste0("__", espece, "$"), names(ens), value = TRUE)
    if (length(cles) < 2) next
    pools <- lapply(cles, function(k) unique(unlist(ens[[k]])))
    names(pools) <- sub(paste0("__", espece, "$"), "", cles)

    for (p in utils::combn(names(pools), 2, simplify = FALSE)) {
      a <- pools[[p[1]]]; b <- pools[[p[2]]]
      if (!length(a) || !length(b)) next
      inter <- length(intersect(a, b))
      res[[length(res) + 1]] <- data.frame(
        ensemble = etiquette, espece = espece,
        condition_A = p[1], condition_B = p[2],
        n_A = length(a), n_B = length(b), n_commun = inter,
        jaccard = inter / length(union(a, b)),
        overlap = inter / min(length(a), length(b)),
        stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, res)
}

RECOUVREMENTS_CONDITIONS <- do.call(rbind, lapply(names(JEUX), function(n)
  recouvrementsConditions(JEUX[[n]], n)))

write.csv(RECOUVREMENTS_CONDITIONS,
          file.path(DIR_TABLES, "03_recouvrements_conditions.csv"),
          row.names = FALSE)

# --- figure de synthèse ---

d <- RECOUVREMENTS[RECOUVREMENTS$serie_A != "TOUS", ]
d$condition <- sub("_.*$", "", d$groupe)
d$espece    <- sub("^.*__", "", d$groupe)
d$culture   <- ifelse(grepl("_Mono__", d$groupe), "Mono", "Co")

p <- ggplot(d, aes(x = condition, y = jaccard, fill = condition)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.8) +
  facet_grid(espece ~ ensemble, labeller = labeller(espece = ESPECES_LABELS)) +
  scale_fill_manual(values = condition.colors, guide = "none") +
  ylim(0, 1) +
  labs(x = NULL, y = "indice de Jaccard entre réplicats",
       title = "Reproductibilité entre cultures indépendantes",
       subtitle = paste("Chaque point est une paire de réplicats.",
                        "seuil_post exclut l'inoculum du critère.")) +
  theme_Publication(base_size = 11, aspect.ratio = 0.8)

ggsave(file.path(DIR_FIGURES, "intersection", "recouvrement_replicats.pdf"),
       p, width = 13, height = 7)

log_msg("")
log_msg("JACCARD ENTRE RÉPLICATS")
for (ens_nom in unique(d$ensemble)) {
  log_msg("  ", ens_nom)
  for (esp in ESPECES) {
    sel <- d$espece == esp & d$ensemble == ens_nom
    if (!any(sel)) next
    log_msg("    ", sprintf("%-11s", esp),
            " taille médiane ", format(round(median(d$n_A[sel])), big.mark = " "),
            "  |  Jaccard ", round(median(d$jaccard[sel]), 3),
            "  (", round(min(d$jaccard[sel]), 3), " – ",
            round(max(d$jaccard[sel]), 3), ")")
  }
}

log_msg("")
log_msg("figures : ", file.path(DIR_FIGURES, "intersection"))
log_end()
