# Table de couleurs universelle : une couleur fixe par séquence de barcode,
# partagée par toutes les figures.
# Adapté de L. Gauthier et M. Gencel, 2_dynamics/color.R.

if (!exists("IMPORT")) {
  chemin <- file.path(DIR_INTERIM, "01_import.rds")
  if (file.exists(chemin)) IMPORT <- readRDS(chemin) else
    stop("Charger d'abord 1_intersection/1_importReshape.R")
}

log_start("0_barcode_colors")

if (!exists("N_COULEURS")) N_COULEURS <- 9000

# --- La palette ---
OKABE_ITO <- c("#E69F00",  # orange
               "#56B4E9",  # bleu ciel
               "#009E73",  # vert bleuté
               "#D55E00",  # vermillon
               "#0072B2",  # bleu
               "#CC79A7",  # rose
               "#F0E442",  # jaune
               "#44546A")  # bleu ardoise

ANGLE_OR <- 137.508   # degrés

paletteMemoire <- function(n) {

  if (n <= 0) return(character(0))
  hex <- character(n)

  # --- niveau 1 : les lignées citées dans le texte -----------------------
  k1 <- min(n, length(OKABE_ITO))
  hex[seq_len(k1)] <- OKABE_ITO[seq_len(k1)]
  if (n == k1) return(hex)

  # --- niveau 2 : teintes vives, bien séparées ---------------------------
  i2 <- (k1 + 1):min(n, 60)
  if (length(i2) > 0) {
    r <- seq_along(i2)
    hex[i2] <- grDevices::hcl(
      h = (r * ANGLE_OR) %% 360,
      c = 68,
      l = c(48, 63, 78)[(r %% 3) + 1]
    )
  }
  if (n <= 60) return(hex)

  # --- niveau 3 : fond, saturation décroissante --------------------------
  i3 <- 61:n
  r <- seq_along(i3)
  prog <- pmin(1, (r - 1) / max(1, length(i3) - 1))
  hex[i3] <- grDevices::hcl(
    h = ((60 + r) * ANGLE_OR) %% 360,
    c = 42 - 28 * prog,
    l = 66 + 18 * prog
  )

  hex
}

# --- Construction de la table ---

construireCouleurs <- function(import = IMPORT, n = N_COULEURS) {

  out <- list()

  for (sp in ESPECES) {

    cles <- grep(paste0("__", sp, "$"), names(import$reshaped), value = TRUE)
    if (!length(cles)) next

    acc <- list()
    for (cle in cles) {
      tf   <- import$reshaped[[cle]]
      post <- tf[tf$variable > 0, ]
      mp   <- tapply(post$value, post$ID, max)
      ce   <- import$centres[[cle]]
      corresp <- setNames(as.character(ce$Center), as.character(ce$ID))
      seqs <- unname(corresp[names(mp)])
      ok <- !is.na(seqs)
      acc[[cle]] <- data.frame(Center = seqs[ok], max_post = as.numeric(mp)[ok],
                               stringsAsFactors = FALSE)
    }

    tab <- do.call(rbind, acc)

    tab <- tab[order(-tab$max_post), ]
    tab <- tab[!duplicated(tab$Center), ]

    n_eff <- min(n, nrow(tab))
    tab <- tab[seq_len(n_eff), ]
    tab$rang <- seq_len(n_eff)
    tab$hex  <- paletteMemoire(n_eff)
    tab$niveau <- ifelse(tab$rang <= 8, "1 - citées",
                  ifelse(tab$rang <= 60, "2 - visibles", "3 - fond"))

    out[[sp]] <- tab

    log_msg("  ", sp, " : ", format(nrow(tab), big.mark = " "),
            " séquences colorées | fréquence de la 60e : ",
            signif(tab$max_post[min(60, nrow(tab))], 3))
  }

  out
}

COULEURS <- construireCouleurs()

# --- Planche de contrôle ---

apercuPalette <- function(n_apercu = 120) {

  hex <- paletteMemoire(n_apercu)
  d <- data.frame(rang = seq_len(n_apercu), hex = hex,
                  niveau = ifelse(seq_len(n_apercu) <= 8, "1 - citées",
                           ifelse(seq_len(n_apercu) <= 60, "2 - visibles", "3 - fond")),
                  stringsAsFactors = FALSE)
  d$ligne   <- ((d$rang - 1) %/% 20) + 1
  d$colonne <- ((d$rang - 1) %% 20) + 1

  ggplot(d, aes(x = colonne, y = -ligne, fill = hex)) +
    geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = rang), size = 2.2, colour = "grey20") +
    scale_fill_identity() +
    facet_wrap(~ niveau, ncol = 1, scales = "free_y") +
    labs(x = NULL, y = NULL,
         title = "Palette des lignées",
         subtitle = paste("Rangs 1-8 : Okabe & Ito, sûre pour les daltonismes.",
                          "Rangs 9-60 : teintes vives séparées par l'angle d'or.",
                          "Au-delà : fond désaturé.")) +
    theme_void(base_size = 10) +
    theme(strip.text = element_text(face = "bold", hjust = 0),
          plot.title = element_text(face = "bold"))
}

ggsave(file.path(DIR_FIGURES, "palette_apercu.pdf"), apercuPalette(),
       width = 8, height = 7)

# --- Sauvegarde ---
for (sp in names(COULEURS)) {
  write.csv(COULEURS[[sp]],
            file.path(DIR_TABLES, paste0("couleurs_", sp, ".csv")),
            row.names = FALSE)
}
saveRDS(COULEURS, file.path(DIR_INTERIM, "couleurs.rds"))

long.color.list <- rep(paletteMemoire(200)[61:200], 60)

log_msg("aperçu : ", file.path(DIR_FIGURES, "palette_apercu.pdf"))
log_msg("écrit : ", file.path(DIR_INTERIM, "couleurs.rds"))
log_end()
