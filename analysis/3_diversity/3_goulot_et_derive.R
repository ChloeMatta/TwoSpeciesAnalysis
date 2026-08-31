# La taille de population explique-t-elle la perte de diversité ?

if (!exists("DIVERSITE")) {
  stop("Charger d'abord 3_diversity/2_plotDiversity.R")
}

log_start("3_diversity_3_part_vs_diversite")

# --- part de chaque espèce dans la librairie ---

partEspece <- function(diversite = DIVERSITE) {

  d <- diversite[, c("serie", "espece", "condition", "temps",
                     "profondeur", "q_0_raref", "q_1", "q_inf", "statut")]

  n_esp <- tapply(d$espece, d$serie, function(x) length(unique(x)))
  cocultures <- names(n_esp)[n_esp == 2]
  d <- d[d$serie %in% cocultures, ]

  tot <- tapply(d$profondeur, list(d$serie, d$temps), sum)
  d$total <- tot[cbind(as.character(d$serie), as.character(d$temps))]
  d$part  <- d$profondeur / d$total

  d
}

PARTS <- partEspece()

write.csv(PARTS, file.path(DIR_TABLES, "06_part_vs_diversite.csv"),
          row.names = FALSE)

log_msg("cocultures retenues : ", length(unique(PARTS$serie)), " séries, ",
        nrow(PARTS), " observations")

# --- le test : à temps fixe, la part explique-t-elle la diversité ? ---

log_msg("")
log_msg("COMPARAISON À TEMPS FIXE — médiane des trois réplicats")
log_msg("  Si la part gouvernait la diversité, les deux colonnes devraient")
log_msg("  varier ensemble à l'intérieur d'un même point temporel.")

resume <- list()

for (sp in unique(PARTS$espece)) {
  log_msg("")
  log_msg("  ", ESPECES_LABELS[[sp]])
  log_msg(sprintf("    %-6s %-10s %10s %12s %8s", "jour", "condition",
                  "part", "q1", "n"))

  for (tt in sort(unique(PARTS$temps))) {
    for (cond in sort(unique(PARTS$condition))) {
      s <- PARTS[PARTS$espece == sp & PARTS$temps == tt &
                   PARTS$condition == cond, ]
      if (!nrow(s)) next
      log_msg(sprintf("    %-6s %-10s %9.3f%% %12s %8d", tt, cond,
                      100 * median(s$part),
                      format(round(median(s$q_1)), big.mark = " "),
                      nrow(s)))
      resume[[length(resume) + 1]] <- data.frame(
        espece = sp, temps = tt, condition = cond,
        part = median(s$part), q1 = median(s$q_1),
        q_inf = median(s$q_inf), n = nrow(s),
        stringsAsFactors = FALSE)
    }
  }
}

RESUME_TF <- do.call(rbind, resume)

# --- le contraste décisif ---

log_msg("")
log_msg("CONTRE-EXEMPLES — paires de conditions à part comparable")
log_msg("  (écart de part inférieur à un facteur 1,5)")

contre <- list()

for (sp in unique(RESUME_TF$espece)) {
  for (tt in sort(unique(RESUME_TF$temps))) {
    s <- RESUME_TF[RESUME_TF$espece == sp & RESUME_TF$temps == tt, ]
    if (nrow(s) < 2) next
    for (p in utils::combn(nrow(s), 2, simplify = FALSE)) {
      a <- s[p[1], ]; b <- s[p[2], ]
      if (!is.finite(a$part) || !is.finite(b$part)) next
      if (!is.finite(a$q1) || !is.finite(b$q1)) next
      rapport_part <- max(a$part, b$part) / min(a$part, b$part)
      rapport_q1   <- max(a$q1, b$q1) / min(a$q1, b$q1)
      if (rapport_part < 1.5 && rapport_q1 > 3) {
        log_msg("    ", sprintf("%-11s t=%-3s", sp, tt),
                a$condition, " ", sprintf("%.2f%%", 100 * a$part),
                " q1=", format(round(a$q1), big.mark = " "),
                "   contre   ",
                b$condition, " ", sprintf("%.2f%%", 100 * b$part),
                " q1=", format(round(b$q1), big.mark = " "),
                "   -> parts x", round(rapport_part, 2),
                ", diversites x", round(rapport_q1, 1))
        contre[[length(contre) + 1]] <- data.frame(
          espece = sp, temps = tt,
          cond_A = a$condition, part_A = a$part, q1_A = a$q1,
          cond_B = b$condition, part_B = b$part, q1_B = b$q1,
          rapport_part = rapport_part, rapport_q1 = rapport_q1,
          stringsAsFactors = FALSE)
      }
    }
  }
}

if (length(contre) == 0) {
  log_msg("    aucun : à part comparable, les diversités le sont aussi.")
  log_msg("    L'hypothèse démographique n'est pas contredite par ces données.")
} else {
  CONTRE <- do.call(rbind, contre)
  write.csv(CONTRE, file.path(DIR_TABLES, "06_contre_exemples.csv"),
            row.names = FALSE)
  log_msg("")
  log_msg("    ", length(contre), " contre-exemple(s). À part comparable, la")
  log_msg("    diversité varie d'un facteur 3 ou plus : la taille de la")
  log_msg("    population ne gouverne pas la diversité.")
}

# --- figures ---

p1 <- ggplot(PARTS, aes(x = temps, y = part, colour = condition,
                        group = interaction(serie, espece))) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.6) +
  facet_wrap(~ espece, labeller = labeller(espece = ESPECES_LABELS)) +
  scale_y_log10(labels = scales::percent) +
  scale_x_continuous(breaks = TIME_BREAKS, labels = TIME_LABELS) +
  scale_colour_manual(values = combinaison.colors, name = NULL) +
  labs(x = "jour", y = "part dans la librairie",
       title = "Composition du consortium au cours du temps",
       subtitle = paste("Part des lectures attribuees a chaque espece.",
                        "Mesure relative, non un nombre de cellules.")) +
  theme_Publication(base_size = 11, aspect.ratio = 0.8)

ggsave(file.path(DIR_FIGURES, "diversity", "part_especes.pdf"),
       p1, width = 11, height = 5.5)

d <- RESUME_TF[is.finite(RESUME_TF$part) & is.finite(RESUME_TF$q1) &
                 RESUME_TF$part > 0 & RESUME_TF$q1 > 0, ]

p2 <- ggplot(d, aes(x = part, y = q1, colour = condition, shape = espece)) +
  geom_point(size = 3.2) +
  facet_wrap(~ temps, nrow = 2,
             labeller = labeller(temps = function(x) paste("jour", x))) +
  scale_x_log10(labels = scales::percent) +
  scale_y_log10() +
  scale_colour_manual(values = combinaison.colors, name = NULL) +
  scale_shape_manual(values = c(ecoli = 16, salmonella = 17),
                     labels = ESPECES_LABELS, name = NULL) +
  labs(x = "part de l'espece dans la librairie",
       y = "q1 - lignees effectives",
       title = "La taille de la population explique-t-elle la diversite ?",
       subtitle = paste("Un panneau par point temporel : le temps ne peut pas",
                        "confondre. Des points de meme abscisse et d'ordonnees",
                        "eloignees refutent l'hypothese demographique.")) +
  theme_Publication(base_size = 10, aspect.ratio = 0.85)

ggsave(file.path(DIR_FIGURES, "diversity",
                 "part_vs_diversite_temps_fixe.pdf"),
       p2, width = 13, height = 7.5)

# --- résumé ---
log_msg("")
log_msg("PART AU DERNIER POINT — médiane des réplicats")
for (sp in unique(PARTS$espece)) {
  for (cond in sort(unique(PARTS$condition))) {
    s <- PARTS[PARTS$espece == sp & PARTS$condition == cond, ]
    if (!nrow(s)) next
    s <- s[s$temps == max(s$temps), ]
    log_msg("  ", sprintf("%-11s %-10s %8.3f %%  |  q1 = %s", sp, cond,
                          100 * median(s$part),
                          format(round(median(s$q_1)), big.mark = " ")))
  }
}

log_msg("")
log_msg("figures : ", file.path(DIR_FIGURES, "diversity"))
log_end()
