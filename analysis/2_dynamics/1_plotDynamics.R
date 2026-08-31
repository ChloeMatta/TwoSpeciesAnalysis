# Dynamiques clonales, sous deux formes complémentaires.
# Adapté de L. Gauthier et M. Gencel, 2_dynamics/1_plotDynamics.R.

if (!exists("IMPORT")) {
  chemin <- file.path(DIR_INTERIM, "01_import.rds")
  if (file.exists(chemin)) IMPORT <- readRDS(chemin) else
    stop("Charger d'abord 1_intersection/1_importReshape.R")
}

if (!exists("COULEURS")) {
  chemin <- file.path(DIR_INTERIM, "couleurs.rds")
  if (file.exists(chemin)) COULEURS <- readRDS(chemin) else
    stop("Charger d'abord 0_config/0_barcode_colors.R")
}

log_start("2_dynamics_1_plotDynamics")

dir.create(file.path(DIR_FIGURES, "dynamics"),
           recursive = TRUE, showWarnings = FALSE)

if (!exists("DYN_SEUIL_COULEUR")) DYN_SEUIL_COULEUR <- 1e-3   # lignes colorées
if (!exists("DYN_SEUIL_AIRE"))    DYN_SEUIL_AIRE    <- 1e-4   # bandes distinctes

log_msg("seuil de coloration : ", DYN_SEUIL_COULEUR,
        "  |  seuil des bandes : ", DYN_SEUIL_AIRE)

# --- préparation d'une série ---

preparer <- function(cle) {

  tf <- IMPORT$reshaped[[cle]]
  ce <- IMPORT$centres[[cle]]
  sp <- sub("^.*__", "", cle)

  corresp <- setNames(as.character(ce$Center), as.character(ce$ID))
  tf$Center <- unname(corresp[as.character(tf$ID)])

  post <- tf[tf$variable > 0, ]
  mp <- tapply(post$value, post$ID, max)
  tf$max_post <- as.numeric(mp[as.character(tf$ID)])
  tf$max_post[is.na(tf$max_post)] <- 0

  pal <- COULEURS[[sp]]
  if (!is.null(pal)) {
    ch <- setNames(pal$hex, pal$Center)
    tf$hex <- unname(ch[tf$Center])
  } else {
    tf$hex <- NA_character_
  }
  tf$hex[is.na(tf$hex)] <- "#cccccc"

  tf
}

# --- graphe en lignes ---

tracerLignes <- function(tf, titre) {

  tf_pos <- tf[tf$value > 0, ]
  n_retires <- nrow(tf) - nrow(tf_pos)

  fond   <- tf_pos
  devant <- tf_pos[tf_pos$max_post > DYN_SEUIL_COULEUR, ]

  couleurs <- devant$hex
  names(couleurs) <- as.character(devant$ID)

  devant$ID <- factor(as.character(devant$ID),
                      levels = unique(as.character(devant$ID)[order(devant$max_post)]))

  p <- ggplot() +
    geom_line(aes(x = variable, y = value, group = ID),
              data = fond, colour = "#CCCCCC", linewidth = 0.25) +
    geom_line(aes(x = variable, y = value, group = ID, colour = ID),
              data = devant, linewidth = 0.8) +
    scale_colour_manual(values = couleurs, guide = "none") +
    scale_y_log10(limits = c(1e-7, 1)) +
    scale_x_continuous(breaks = TIME_BREAKS, labels = TIME_LABELS,
                       limits = range(tf$variable)) +
    labs(x = "jour", y = "fréquence de la lignée", title = titre,
         subtitle = paste0("en couleur : lignées dépassant ", DYN_SEUIL_COULEUR,
                           " après T0  |  courbe interrompue = non détectée")) +
    theme_Publication(base_size = 11, aspect.ratio = 0.7) +
    coord_cartesian(expand = FALSE)

  list(plot = p, n_non_detectes = n_retires)
}

# --- graphe en aires empilées ---

tracerAires <- function(tf, titre) {

  grosses <- tf[tf$max_post > DYN_SEUIL_AIRE, ]
  petites <- tf[tf$max_post <= DYN_SEUIL_AIRE, ]

  part_reste <- 0

  if (nrow(petites) > 0) {
    reste <- aggregate(value ~ variable, data = petites, FUN = sum)
    reste$ID       <- "autres"
    reste$hex      <- "#DDDDDD"
    reste$max_post <- 0
    part_reste <- round(100 * mean(reste$value), 1)
    cols <- c("ID", "variable", "value", "hex", "max_post")
    grosses <- rbind(grosses[, cols], reste[, cols])
  }

  grosses$ID <- factor(as.character(grosses$ID),
                       levels = unique(as.character(grosses$ID)[order(grosses$max_post)]))

  couleurs <- grosses$hex
  names(couleurs) <- as.character(grosses$ID)

  p <- ggplot(grosses, aes(x = variable, y = value, group = ID, fill = ID)) +
    geom_area() +
    scale_fill_manual(values = couleurs, guide = "none") +
    scale_x_continuous(breaks = TIME_BREAKS, labels = TIME_LABELS) +
    labs(x = "jour", y = "fréquence cumulée", title = titre,
         subtitle = paste0("bande grise : lignées sous ", DYN_SEUIL_AIRE,
                           ", soit ", part_reste,
                           " % de la population en moyenne")) +
    theme_Publication(base_size = 11, aspect.ratio = 0.6) +
    coord_cartesian(expand = FALSE)

  list(plot = p, part_reste = part_reste, n_bandes = length(unique(grosses$ID)))
}

# --- exécution ---
resume <- list()
lignes_par_groupe <- list()

for (cle in names(IMPORT$reshaped)) {

  serie  <- sub("__.*$", "", cle)
  espece <- sub("^.*__", "", cle)
  cond   <- sub("_R[0-9]+$", "", serie)
  titre  <- paste0(serie, " - ", ESPECES_LABELS[[espece]])

  tf <- preparer(cle)

  # --- lignes ------------------------------------------------------------
  l <- tracerLignes(tf, titre)
  ggsave(file.path(DIR_FIGURES, "dynamics", paste0(cle, "_lignes.pdf")),
         l$plot, width = 7, height = 5)

  grp <- paste(cond, espece, sep = "__")
  lignes_par_groupe[[grp]] <- c(lignes_par_groupe[[grp]], list(l$plot))

  # --- aires -------------------------------------------------------------
  a <- tracerAires(tf, titre)
  ggsave(file.path(DIR_FIGURES, "dynamics", paste0(cle, "_aires.png")),
         a$plot, width = 7, height = 4.5, dpi = 200)

  # --- chiffres ----------------------------------------------------------
  dernier    <- max(tf$variable)
  au_dernier <- tf$value[tf$variable == dernier]
  n_colorees <- length(unique(tf$ID[tf$max_post > DYN_SEUIL_COULEUR]))

  resume[[cle]] <- data.frame(
    serie = serie, espece = espece, condition = cond,
    n_lignees  = length(unique(tf$ID)),
    n_colorees = n_colorees,
    n_bandes   = a$n_bandes,
    pct_agrege = a$part_reste,
    pct_non_detecte = round(100 * l$n_non_detectes / nrow(tf), 1),
    freq_dominante_fin   = max(au_dernier),
    n_lignees_au_dernier = sum(au_dernier > 0),
    stringsAsFactors = FALSE)

  log_msg("  ", sprintf("%-26s", cle),
          " ", format(length(unique(tf$ID)), big.mark = " "), " lignées | ",
          n_colorees, " colorées | dominante à ",
          round(100 * max(au_dernier), 1), " % en fin de série")
}

RESUME_DYN <- do.call(rbind, resume)
rownames(RESUME_DYN) <- NULL
write.csv(RESUME_DYN, file.path(DIR_TABLES, "04_dynamique_resume.csv"),
          row.names = FALSE)

# --- panneaux combinés ---

for (grp in names(lignes_par_groupe)) {
  plots <- lignes_par_groupe[[grp]]
  if (length(plots) < 2) next
  combine <- cowplot::plot_grid(plotlist = plots, nrow = 1, align = "hv")
  ggsave(file.path(DIR_FIGURES, "dynamics", paste0("combine_", grp, ".pdf")),
         combine, width = 6 * length(plots), height = 5, limitsize = FALSE)
}

# --- résumé ---
log_msg("")
log_msg("CONCENTRATION EN FIN DE SÉRIE — fréquence de la lignée dominante")
for (esp in ESPECES) {
  s <- RESUME_DYN[RESUME_DYN$espece == esp, ]
  if (!nrow(s)) next
  log_msg("  ", esp, " : médiane ",
          round(100 * median(s$freq_dominante_fin), 1), " %  (",
          round(100 * min(s$freq_dominante_fin), 1), " – ",
          round(100 * max(s$freq_dominante_fin), 1), " %)")
}

log_msg("")
log_msg("PAR CONDITION — médiane des trois réplicats")
for (esp in ESPECES) {
  for (cond in COMBINAISONS_VALIDES) {
    s <- RESUME_DYN[RESUME_DYN$espece == esp & RESUME_DYN$condition == cond, ]
    if (!nrow(s)) next
    log_msg("  ", sprintf("%-11s %-10s", esp, cond),
            " dominante ", sprintf("%5.1f", 100 * median(s$freq_dominante_fin)),
            " %  |  lignées encore détectées ",
            format(round(median(s$n_lignees_au_dernier)), big.mark = " "))
  }
}

log_msg("")
log_msg("figures : ", file.path(DIR_FIGURES, "dynamics"))
log_end()
