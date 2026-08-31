# Les mêmes clusters, tracés à l'échelle de la librairie.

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
D_INTERIM <- .dir("DIR_INTERIM", file.path("results", "interim"))
D_DOBLIN  <- file.path(dirname(D_TABLES), "doblin")
D_CLUST   <- file.path(D_DOBLIN, "clusters")

library(ggplot2)

if (!exists("IMPORT")) {
  chemin <- file.path(D_INTERIM, "01_import.rds")
  IMPORT <- readRDS(chemin)
}
SERIES <- if (is.list(IMPORT) && !is.null(IMPORT$brut)) IMPORT$brut else IMPORT

MIN_MEMBRES <- 8

# --- part de chaque espèce dans la librairie ---
log_start("4_doblin_4 — clusters à l'échelle de la librairie")

.prep <- function(d) {
  d$Time  <- as.numeric(as.character(d$Time))
  d$ID    <- as.character(d$ID)
  d$Reads <- as.numeric(d$Reads)
  d[d$Reads > 0, ]
}

parts <- list()

for (cle in names(SERIES)) {

  base <- sub("__.*$", "", cle)
  esp  <- sub("^.*__", "", cle)
  d <- .prep(SERIES[[cle]])
  if (!nrow(d)) next

  ids_t0 <- unique(d$ID[d$Time == 0])
  da <- d[d$ID %in% ids_t0, ]

  for (tt in sort(unique(d$Time)))
    parts[[length(parts) + 1L]] <- data.frame(
      serie = base, espece = esp, temps = tt,
      reads_brut  = sum(d$Reads[d$Time == tt]),
      reads_ancre = sum(da$Reads[da$Time == tt]),
      stringsAsFactors = FALSE)
}

P <- do.call(rbind, parts)

P$part_brut <- NA_real_; P$part_ancre <- NA_real_
for (s in unique(P$serie)) for (tt in unique(P$temps[P$serie == s])) {
  i <- P$serie == s & P$temps == tt
  if (sum(i) < 1) next
  P$part_brut[i]  <- P$reads_brut[i]  / sum(P$reads_brut[i])
  P$part_ancre[i] <- P$reads_ancre[i] / sum(P$reads_ancre[i])
}
write.csv(P, file.path(D_TABLES, "doblin_part_especes.csv"), row.names = FALSE)

log_msg("")
log_msg("PART DE SALMONELLA DANS LA LIBRAIRIE (jeu ancre sur T0)")
sal <- P[P$espece == "salmonella", ]
tps <- sort(unique(sal$temps))
log_msg(sprintf("   %-14s%s", "serie",
                paste(sprintf("%9s", paste0("D", tps)), collapse = "")))
for (s in sort(unique(sal$serie))) {
  v <- vapply(tps, function(tt) {
    x <- sal$part_ancre[sal$serie == s & sal$temps == tt]
    if (length(x)) x[1] else NA_real_ }, numeric(1))
  log_msg(sprintf("   %-14s%s", s,
                  paste(sprintf("%8.2f%%", 100 * v), collapse = "")))
}

theme_ici <- if (exists("theme_Publication")) theme_Publication else
  function(...) theme_bw()

p0 <- ggplot(P[P$espece == "salmonella", ],
             aes(temps, part_ancre, group = serie)) +
  geom_line(linewidth = 0.8, colour = "#D55E00") +
  geom_point(size = 1.6, colour = "#D55E00") +
  facet_wrap(~ sub("_R[0-9]+$", "", serie)) +
  scale_y_log10(labels = function(x) paste0(100 * x, " %")) +
  scale_x_continuous(breaks = tps) +
  labs(x = "jour", y = "part de Salmonella dans la librairie",
       title = "Ce que les figures Doblin ne montrent pas",
       subtitle = paste("Les frequences y sont normalisees a 1 dans chaque",
                        "espece : cette chute y est invisible.")) +
  theme_ici(base_size = 10)
suppressWarnings(ggsave(file.path(D_FIGURES, "doblin_part_especes.pdf"), p0,
                        width = 10, height = 7))

# --- clusters à l'échelle absolue ---
f_seuils <- file.path(D_TABLES, "doblin_seuils_proposes.csv")
SEU <- read.csv(f_seuils, stringsAsFactors = FALSE)
SEU$espece <- sub("^.*__", "", SEU$serie)
commun <- tapply(SEU$seuil_auto, SEU$espece, median)

for (i in seq_len(nrow(SEU))) {

  cle <- SEU$serie[i]
  base <- sub("__.*$", "", cle); esp <- sub("^.*__", "", cle)
  f_rds <- file.path(D_DOBLIN, paste0(cle, "_hclust.rds"))
  f_csv <- file.path(D_DOBLIN, paste0(cle, "_filtered.csv"))
  if (!file.exists(f_rds) || !file.exists(f_csv)) next

  obj <- readRDS(f_rds)
  x <- read.csv(f_csv, check.names = FALSE, stringsAsFactors = FALSE)
  meta <- c("ID", "mean", "max", "points", "reads_total", "points_hors_t0")
  freq <- as.matrix(x[, !(names(x) %in% meta), drop = FALSE])
  temps <- as.numeric(colnames(freq))

  pe <- vapply(temps, function(tt) {
    v <- P$part_ancre[P$serie == base & P$espece == esp & P$temps == tt]
    if (length(v)) v[1] else NA_real_ }, numeric(1))
  if (any(is.na(pe))) { log_msg("   ", cle, " : part d'espece incomplete"); next }

  lib <- sweep(freq, 2, pe, `*`)

  sc <- round(as.numeric(commun[esp]), 2)
  cl <- cutree(obj$clust, h = sc)
  taille <- table(cl)
  gardes <- as.integer(names(taille)[taille >= MIN_MEMBRES])
  sel <- which(cl %in% gardes)
  if (!length(sel)) next

  long <- data.frame(
    ID = rep(x$ID[sel], times = ncol(lib)),
    Time = rep(temps, each = length(sel)),
    f = as.numeric(lib[sel, , drop = FALSE]),
    cluster = rep(cl[sel], times = ncol(lib)),
    stringsAsFactors = FALSE)
  long$f <- pmax(long$f, 1e-9)

  med <- aggregate(f ~ cluster + Time, data = long, FUN = median)

  p <- ggplot(long, aes(Time, f)) +
    geom_line(aes(group = ID), colour = "grey65", alpha = 0.4,
              linewidth = 0.3) +
    geom_line(data = med, aes(Time, f), colour = "black", linewidth = 0.9) +
    facet_wrap(~ cluster) +
    scale_y_log10() + scale_x_continuous(breaks = temps) +
    labs(x = "jour", y = "frequence dans la librairie totale",
         title = paste0(cle, " — echelle absolue (seuil ", sc, ")"),
         subtitle = paste("Memes clusters qu'au module 2 ; seul l'axe change.",
                          "Noir : mediane du cluster.")) +
    theme_ici(base_size = 9)
  suppressWarnings(ggsave(file.path(D_CLUST, paste0(cle, "_absolu.pdf")), p,
                          width = 12, height = 8))

  log_msg(sprintf("   %-26s %d clusters | part de l'espece %.3f -> %.3f",
                  cle, length(gardes), pe[1], pe[length(pe)]))
}

log_msg(""); log_msg("figures : ", D_CLUST, " et ", D_FIGURES)

if (exists("log_end")) {
  ok <- tryCatch({ log_end(T_MODULE); TRUE }, error = function(e) FALSE)
  if (!ok) tryCatch(log_end(), error = function(e)
    log_msg("terminé en ",
            round(difftime(Sys.time(), T_MODULE, units = "secs")), " s"))
} else {
  log_msg("terminé en ",
          round(difftime(Sys.time(), T_MODULE, units = "secs")), " s")
}
