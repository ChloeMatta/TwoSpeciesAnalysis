# Les lignées tardives ont-elles crû, ou sont-elles apparues ?

if (!exists("log_msg"))   log_msg   <- function(...) cat(..., "\n", sep = "")
if (!exists("log_start")) log_start <- function(x) log_msg("\n=== ", x, " ===")
if (!exists("log_end"))   log_end   <- function() log_msg("=== fin ===\n")

.dir <- function(nom, defaut) {
  if (exists(nom)) get(nom) else {
    dir.create(defaut, recursive = TRUE, showWarnings = FALSE); defaut
  }
}
D_TABLES  <- .dir("DIR_TABLES",  file.path("results", "tables"))
D_FIGURES <- .dir("DIR_FIGURES", file.path("results", "figures"))
D_INTERIM <- .dir("DIR_INTERIM", file.path("results", "interim"))

if (!exists("IMPORT")) {
  chemin <- file.path(D_INTERIM, "01_import.rds")
  if (!file.exists(chemin))
    stop("IMPORT introuvable. Lancer d'abord 1_intersection/1_importReshape.R")
  IMPORT <- readRDS(chemin)
}

SERIES <- if (is.list(IMPORT) && !is.null(IMPORT$brut)) IMPORT$brut else IMPORT
stopifnot(is.list(SERIES), length(SERIES) > 0)

.verifie <- function(d, cle) {
  manquant <- setdiff(c("ID", "Time", "Reads"), names(d))
  if (length(manquant))
    stop("colonnes absentes de ", cle, " : ", paste(manquant, collapse = ", "))
  d$Time  <- as.numeric(as.character(d$Time))
  d$ID    <- as.character(d$ID)          # jamais de facteur, jamais de match rate
  d$Reads <- as.numeric(d$Reads)
  d
}

log_start("0_qc_8 — trajectoires des lignées tardives")
log_msg(length(SERIES), " séries chargées")

# --- trajectoires brutes des lignées tardives ---

CIBLES <- c("Lac_Co_R1__salmonella", "Lac_Co_R2__salmonella",
            "Lac_Co_R3__salmonella", "Ace_Mono_R3__salmonella",
            "Lac_Co_R1__ecoli")
CIBLES <- intersect(CIBLES, names(SERIES))
if (!length(CIBLES)) CIBLES <- names(SERIES)[1:min(4, length(SERIES))]

log_msg("")
log_msg("1. TRAJECTOIRES BRUTES — lectures par point temporel")
log_msg("   Les dix lignées hors T0 les plus abondantes de chaque série.")
log_msg("   0 -> 2 -> 5 -> 20 -> 15000 : elle a cru.")
log_msg("   0 -> 0 -> 0 -> 0 -> 15000  : elle est apparue.")

traj <- list()

for (cle in CIBLES) {

  d <- .verifie(SERIES[[cle]], cle)
  ids_t0 <- unique(d$ID[d$Time == 0 & d$Reads > 0])

  m <- xtabs(Reads ~ ID + Time, data = d)
  temps <- as.numeric(colnames(m))
  hors  <- !(rownames(m) %in% ids_t0)

  if (!any(hors)) { log_msg("   ", cle, " : aucune lignée hors T0"); next }

  score <- rowSums(m); score[!hors] <- -1
  sel <- order(-score, rownames(m))[seq_len(min(10, sum(hors)))]

  log_msg("")
  log_msg("   ", cle)
  log_msg(sprintf("     %-10s%s", "ID",
                  paste(sprintf("%10s", paste0("D", temps)), collapse = "")))

  for (i in sel) {
    log_msg(sprintf("     %-10s%s", rownames(m)[i],
                    paste(sprintf("%10s",
                                  formatC(m[i, ], format = "d", big.mark = " ")),
                          collapse = "")))
    traj[[length(traj) + 1L]] <- data.frame(
      serie = cle, ID = rownames(m)[i],
      temps = temps, lectures = as.numeric(m[i, ]),
      stringsAsFactors = FALSE)
  }
}

TRAJ <- if (length(traj)) do.call(rbind, traj) else NULL
if (!is.null(TRAJ))
  write.csv(TRAJ, file.path(D_TABLES, "qc_trajectoires_tardives.csv"),
            row.names = FALSE)

# --- les dominantes de T0 s'effondrent-elles ? ---

log_msg("")
log_msg("2. PART COLLECTIVE DES LIGNÉES DOMINANTES DE T0")
log_msg("   (le plus petit groupe portant la moitié des lectures à T0)")

dom <- list()

for (cle in names(SERIES)) {

  d <- .verifie(SERIES[[cle]], cle)
  t0 <- d[d$Time == 0 & d$Reads > 0, ]
  if (!nrow(t0)) next

  t0 <- t0[order(-t0$Reads, as.character(t0$ID)), ]
  ids_dom <- t0$ID[seq_len(which(cumsum(t0$Reads) / sum(t0$Reads) >= 0.5)[1])]

  for (tt in sort(unique(d$Time))) {
    dt <- d[d$Time == tt, ]
    if (!sum(dt$Reads)) next
    dom[[length(dom) + 1L]] <- data.frame(
      serie  = sub("__.*$", "", cle),
      espece = sub("^.*__", "", cle),
      temps  = tt,
      n_dominantes = length(ids_dom),
      part = sum(dt$Reads[dt$ID %in% ids_dom]) / sum(dt$Reads),
      stringsAsFactors = FALSE)
  }
}

DOM <- do.call(rbind, dom)
write.csv(DOM, file.path(D_TABLES, "qc_dominantes_t0.csv"), row.names = FALSE)

tps_tous <- sort(unique(DOM$temps))
log_msg(sprintf("   %-12s%-7s%s", "espece", "n",
                paste(sprintf("%9s", paste0("D", tps_tous)), collapse = "")))
for (esp in sort(unique(DOM$espece))) {
  s <- DOM[DOM$espece == esp, ]
  vals <- vapply(tps_tous, function(tt) median(s$part[s$temps == tt]),
                 numeric(1))
  log_msg(sprintf("   %-12s%-7s%s", esp, round(median(s$n_dominantes)),
                  paste(sprintf("%8.1f%%", 100 * vals), collapse = "")))
}
log_msg("")
log_msg("   Médianes sur toutes les séries. Une chute entre D3 et D6 chez")
log_msg("   Salmonella rendrait la remontée des autres purement mécanique.")

# --- étaient-elles visibles au point précédent ? ---

SEUIL_ABONDANT <- 100

log_msg("")
log_msg("3. LIGNÉES DEVENUES ABONDANTES, DÉJÀ VISIBLES AU POINT PRÉCÉDENT ?")
log_msg("   parmi celles absentes de T0 dépassant ", SEUIL_ABONDANT, " lectures")

vis <- list()

for (cle in names(SERIES)) {

  d <- .verifie(SERIES[[cle]], cle)
  ids_t0 <- unique(d$ID[d$Time == 0 & d$Reads > 0])
  tps <- sort(unique(d$Time))
  if (length(tps) < 2) next

  for (i in seq_along(tps)[-1]) {

    dt <- d[d$Time == tps[i], ]
    dp <- d[d$Time == tps[i - 1], ]

    abondantes <- dt$ID[dt$Reads >= SEUIL_ABONDANT & !(dt$ID %in% ids_t0)]
    if (!length(abondantes)) next

    avant <- dp$Reads[match(abondantes, dp$ID)]
    avant[is.na(avant)] <- 0

    vis[[length(vis) + 1L]] <- data.frame(
      serie  = sub("__.*$", "", cle),
      espece = sub("^.*__", "", cle),
      temps  = tps[i],
      n_abondantes = length(abondantes),
      pct_vues_avant = 100 * mean(avant > 0),
      mediane_lectures_avant = median(avant),
      stringsAsFactors = FALSE)
  }
}

VIS <- do.call(rbind, vis)
write.csv(VIS, file.path(D_TABLES, "qc_visibilite_avant.csv"), row.names = FALSE)

log_msg(sprintf("   %-12s%-6s%14s%15s%18s", "espece", "jour", "n abondantes",
                "% vues avant", "lectures avant"))
for (esp in sort(unique(VIS$espece))) {
  for (tt in sort(unique(VIS$temps))) {
    s <- VIS[VIS$espece == esp & VIS$temps == tt, ]
    if (!nrow(s)) next
    log_msg(sprintf("   %-12s%-6s%14s%14.1f%%%18s", esp, tt,
                    format(round(median(s$n_abondantes)), big.mark = " "),
                    median(s$pct_vues_avant),
                    format(round(median(s$mediane_lectures_avant)),
                           big.mark = " ")))
  }
  log_msg("")
}

log_msg("   Une lignée qui croît est vue avant de devenir abondante.")
log_msg("   Pourcentage élevé + comptes croissants -> hypothèse A.")
log_msg("   Pourcentage faible -> apparition brutale, hypothèse C.")

# --- figures ---
if (requireNamespace("ggplot2", quietly = TRUE)) {

  library(ggplot2)

  theme_ici <- if (exists("theme_Publication")) theme_Publication else
    function(...) theme_bw()

  brk <- if (exists("TIMEPOINT_JOURS")) as.numeric(TIMEPOINT_JOURS) else
    sort(unique(DOM$temps))
  lab <- if (exists("TIMEPOINT_JOURS")) names(TIMEPOINT_JOURS) else brk

  if (!is.null(TRAJ)) {
    TRAJ$y <- pmax(TRAJ$lectures, 0.5)   # les zeros places a 0,5 pour le log
    p1 <- ggplot(TRAJ, aes(temps, y, group = interaction(serie, ID))) +
      geom_line(colour = "#D55E00", alpha = 0.8, linewidth = 0.7) +
      geom_point(colour = "#D55E00", size = 1.4) +
      facet_wrap(~ serie, scales = "free_y") +
      scale_y_log10() +
      scale_x_continuous(breaks = brk, labels = lab) +
      labs(x = "jour", y = "lectures (echelle log ; 0 place a 0,5)",
           title = "Trajectoires des lignees absentes de T0",
           subtitle = paste("Une montee progressive signe une croissance ;",
                            "un saut depuis zero, une apparition.")) +
      theme_ici(base_size = 10)
    ggsave(file.path(D_FIGURES, "qc_trajectoires_tardives.pdf"), p1,
           width = 12, height = 8)
  }

  col_esp <- if (exists("especes.colors")) especes.colors else
    c(ecoli = "#0072B2", salmonella = "#D55E00")

  p2 <- ggplot(DOM, aes(temps, part, colour = espece,
                        group = interaction(serie, espece))) +
    geom_line(linewidth = 0.8, alpha = 0.85) +
    geom_point(size = 1.5) +
    scale_x_continuous(breaks = brk, labels = lab) +
    scale_y_continuous(labels = function(x) paste0(100 * x, " %")) +
    scale_colour_manual(values = col_esp, name = NULL) +
    labs(x = "jour", y = "part des lignees dominantes de T0",
         title = "Les lignees dominantes au depart s'effondrent-elles ?",
         subtitle = paste("Une chute entre D3 et D6 rendrait mecanique la",
                          "remontee des autres.")) +
    theme_ici(base_size = 11)
  ggsave(file.path(D_FIGURES, "qc_dominantes_t0.pdf"), p2,
         width = 9, height = 6)

  log_msg("")
  log_msg("figures : ", D_FIGURES)
}

log_end()
