# Trace les trois nombres de Hill au cours du temps, un panneau par indice.
# Adapté de L. Gauthier et M. Gencel, 3_diversity/2_plotDiversity.R.

if (!exists("IMPORT")) {
  chemin <- file.path(DIR_INTERIM, "01_import.rds")
  if (file.exists(chemin)) IMPORT <- readRDS(chemin) else
    stop("Charger d'abord 1_intersection/1_importReshape.R")
}
if (!exists("diversiteSerie")) {
  stop("Charger d'abord 3_diversity/1_calculateDiversity.R")
}

log_start("3_diversity_2_plotDiversity")

dir.create(file.path(DIR_FIGURES, "diversity"),
           recursive = TRUE, showWarnings = FALSE)

log_msg("rarefaction de q0 : ", isTRUE(RAREFIER_Q0))

# --- couleurs par combinaison ---

if (!exists("combinaison.colors")) {
  eclaircir <- function(hex, f = 0.45) {
    rgb <- grDevices::col2rgb(hex)[, 1]
    grDevices::rgb(t(rgb + (255 - rgb) * f), maxColorValue = 255)
  }
  combinaison.colors <- vapply(COMBINAISONS_VALIDES, function(cb) {
    milieu <- sub("_.*$", "", cb)
    base <- if (milieu %in% names(condition.colors))
      condition.colors[[milieu]] else "#666666"
    if (grepl("_Mono$", cb)) eclaircir(base) else base
  }, character(1))
  names(combinaison.colors) <- COMBINAISONS_VALIDES
}

# --- cibles de raréfaction ---
CIBLES <- list()
for (esp in ESPECES) {
  var_forcee <- paste0("RAREFACTION_CIBLE_", toupper(esp))
  CIBLES[[esp]] <- if (exists(var_forcee)) {
    v <- get(var_forcee)
    log_msg("  ", esp, " : cible imposée à ", format(v, big.mark = " "))
    list(cible = v, plancher = NA_real_)
  } else {
    cibleRarefaction(IMPORT, esp)
  }
}

# --- calcul ---
res <- list()

for (cle in names(IMPORT$brut)) {

  serie  <- sub("__.*$", "", cle)
  espece <- sub("^.*__", "", cle)

  d <- diversiteSerie(IMPORT$brut[[cle]],
                      CIBLES[[espece]]$cible,
                      CIBLES[[espece]]$plancher)

  d$serie     <- serie
  d$espece    <- espece
  d$condition <- sub("_R[0-9]+$", "", serie)   # Lac_Co, Met_Mono, ...
  d$replicat  <- sub("^.*_", "", serie)

  res[[cle]] <- d
}

DIVERSITE <- do.call(rbind, res)
rownames(DIVERSITE) <- NULL

write.csv(DIVERSITE, file.path(DIR_TABLES, "05_diversite.csv"),
          row.names = FALSE)

log_msg("")
log_msg("STATUT DES ÉCHANTILLONS")
for (esp in ESPECES) {
  s <- DIVERSITE[DIVERSITE$espece == esp, ]
  if (!nrow(s)) next
  tb <- table(s$statut)
  log_msg("  ", sprintf("%-11s", esp), " ",
          paste(paste0(names(tb), " : ", as.integer(tb)), collapse = "  |  "))
}

eff <- DIVERSITE[DIVERSITE$statut == "effondré", ]
if (nrow(eff) > 0) {
  log_msg("")
  log_msg("ÉCHANTILLONS EFFONDRÉS — l'espèce y est quasi absente")
  for (i in order(eff$espece, eff$serie, eff$temps)) {
    log_msg("  ", sprintf("%-11s %-14s t=%-3s", eff$espece[i], eff$serie[i],
                          eff$temps[i]),
            format(round(eff$profondeur[i]), big.mark = " "), " lectures")
  }
}

# --- ce que la raréfaction a changé ---
if (isTRUE(RAREFIER_Q0) && any(is.finite(DIVERSITE$q_0_raref))) {

  d <- DIVERSITE[is.finite(DIVERSITE$q_0_raref), ]
  d$ecart_pct <- 100 * (d$q_0 - d$q_0_raref) / d$q_0

  log_msg("")
  log_msg("EFFET DE LA RARÉFACTION SUR q0")
  for (esp in ESPECES) {
    s <- d[d$espece == esp, ]
    if (!nrow(s)) next
    log_msg("  ", sprintf("%-11s", esp),
            " cible ", format(round(s$cible_rarefaction[1]), big.mark = " "),
            " lectures | q0 reduit de ",
            round(median(s$ecart_pct), 1), " % en mediane (",
            round(min(s$ecart_pct), 1), " - ",
            round(max(s$ecart_pct), 1), " %)")
  }

  long <- rbind(
    data.frame(d[, c("serie", "espece", "condition", "temps")],
               version = "brut",    q0 = d$q_0),
    data.frame(d[, c("serie", "espece", "condition", "temps")],
               version = "rarefie", q0 = d$q_0_raref))

  p <- ggplot(long, aes(x = temps, y = q0, colour = version,
                        group = interaction(serie, version))) +
    geom_line(linewidth = 0.7, alpha = 0.85) +
    facet_grid(espece ~ condition, labeller = labeller(espece = ESPECES_LABELS)) +
    scale_y_log10() +
    scale_x_continuous(breaks = TIME_BREAKS, labels = TIME_LABELS) +
    scale_colour_manual(values = c(brut = "#CC79A7", rarefie = "#0072B2")) +
    labs(x = "jour", y = "q0 - nombre de lignees", colour = NULL,
         title = "Ce que la rarefaction corrige",
         subtitle = paste("L'ecart entre les deux courbes est la part de la",
                          "variation qui n'etait qu'un effet de profondeur.")) +
    theme_Publication(base_size = 10, aspect.ratio = 0.8)

  ggsave(file.path(DIR_FIGURES, "diversity", "q0_brut_vs_rarefie.pdf"),
         p, width = 13, height = 6)
}

# --- les trois indices, suivant la référence ---
colonneQ0 <- if (isTRUE(RAREFIER_Q0) &&
                 any(is.finite(DIVERSITE$q_0_raref))) "q_0_raref" else "q_0"

log_msg("")
log_msg("q0 trace : ", colonneQ0)

for (esp in ESPECES) {

  d <- DIVERSITE[DIVERSITE$espece == esp, ]
  if (!nrow(d)) next
  d$q0_trace <- d[[colonneQ0]]

  panneau <- function(colonne, titre, sous_titre = NULL) {
    dd <- d[is.finite(d[[colonne]]), ]
    ggplot(dd, aes(x = temps, y = .data[[colonne]],
                   colour = condition, group = serie)) +
      geom_line(linewidth = 1) +
      geom_point(aes(shape = statut), size = 1.8) +
      scale_shape_manual(values = c(ok = 16, "sous la cible" = 17,
                                    "effondré" = 1), name = NULL) +
      scale_y_log10() +
      scale_x_continuous(breaks = TIME_BREAKS, labels = TIME_LABELS) +
      scale_colour_manual(values = combinaison.colors, name = NULL) +
      labs(x = "jour", y = titre, subtitle = sous_titre) +
      theme_Publication(base_size = 11, aspect.ratio = 0.9)
  }

  p0 <- panneau("q0_trace", "q0 - richesse",
                if (colonneQ0 == "q_0_raref")
                  paste("rarefie a",
                        format(round(CIBLES[[esp]]$cible), big.mark = " "),
                        "lectures") else "brut")
  p1 <- panneau("q_1",   "q1 - lignees effectives", "non rarefie")
  pi <- panneau("q_inf", "q-inf - inverse de la dominante", "non rarefie")

  fig <- ggpubr::ggarrange(p0, p1, pi, ncol = 3, nrow = 1,
                           common.legend = TRUE, legend = "bottom")
  fig <- ggpubr::annotate_figure(
    fig, top = ggpubr::text_grob(ESPECES_LABELS[[esp]],
                                 face = "bold", size = 13))

  ggsave(file.path(DIR_FIGURES, "diversity", paste0("diversite_", esp, ".pdf")),
         fig, width = 15, height = 5.5)
}

# --- lecture par condition ---
dernier <- do.call(rbind, lapply(split(DIVERSITE, DIVERSITE$serie), function(s) {
  s[s$temps == max(s$temps), ]
}))
rownames(dernier) <- NULL
dernier$q0_trace <- dernier[[colonneQ0]]

long_fin <- rbind(
  data.frame(dernier[, c("espece", "condition", "serie", "statut")],
             indice = "q0 (richesse)",     valeur = dernier$q0_trace),
  data.frame(dernier[, c("espece", "condition", "serie", "statut")],
             indice = "q1 (effectives)",   valeur = dernier$q_1),
  data.frame(dernier[, c("espece", "condition", "serie", "statut")],
             indice = "q-inf (dominante)", valeur = dernier$q_inf))

long_fin$indice <- factor(long_fin$indice,
                          levels = c("q0 (richesse)", "q1 (effectives)",
                                     "q-inf (dominante)"))
long_fin <- long_fin[is.finite(long_fin$valeur), ]

p <- ggplot(long_fin, aes(x = condition, y = valeur, fill = condition)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5) +
  geom_jitter(aes(shape = statut), width = 0.12, size = 2.2) +
  scale_shape_manual(values = c(ok = 16, "sous la cible" = 17,
                                "effondré" = 1), name = NULL) +
  facet_grid(espece ~ indice, scales = "free_y",
             labeller = labeller(espece = ESPECES_LABELS)) +
  scale_y_log10() +
  scale_fill_manual(values = combinaison.colors, guide = "none") +
  labs(x = NULL, y = "nombre de lignees",
       title = "Diversite au dernier point de chaque serie",
       subtitle = "Trois replicats par condition ; cercle creux = espece effondree") +
  theme_Publication(base_size = 10, aspect.ratio = 0.9) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

ggsave(file.path(DIR_FIGURES, "diversity", "diversite_par_condition.pdf"),
       p, width = 12, height = 7)

# --- résumé ---
log_msg("")
log_msg("DIVERSITE AU DERNIER POINT — mediane des trois replicats")
log_msg(sprintf("  %-11s %-10s %10s %10s %8s %6s %s", "espece", "condition",
                "q0", "q1", "q-inf", "n_q0", "statut"))
for (esp in ESPECES) {
  for (cond in COMBINAISONS_VALIDES) {
    s <- dernier[dernier$espece == esp & dernier$condition == cond, ]
    if (!nrow(s)) next
    s_q0 <- s$q0_trace[is.finite(s$q0_trace)]
    st <- names(sort(table(s$statut), decreasing = TRUE))[1]
    log_msg(sprintf("  %-11s %-10s %10s %10s %8.1f %6d %s", esp, cond,
                    if (length(s_q0)) format(round(median(s_q0)), big.mark = " ") else "NA",
                    format(round(median(s$q_1)), big.mark = " "),
                    median(s$q_inf), length(s_q0), st))
  }
}

log_msg("")
log_msg("  n_q0 = replicats ayant un q0 rarefiable au dernier point.")
log_msg("  Un statut 'effondre' signifie que l'espece a quasiment disparu :")
log_msg("  q1 et q-inf y restent lisibles, q0 non.")
log_msg("")
log_msg("figures : ", file.path(DIR_FIGURES, "diversity"))
log_end()
