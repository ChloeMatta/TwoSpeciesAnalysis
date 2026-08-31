# Pourquoi si peu de lignées de S. enterica passent les filtres de Doblin.

if (!exists("IMPORT")) {
  chemin <- file.path(DIR_INTERIM, "01_import.rds")
  if (file.exists(chemin)) IMPORT <- readRDS(chemin) else
    stop("Charger d'abord 1_intersection/1_importReshape.R")
}

log_start("0_qc_2_salmonella")

# --- A. distribution des comptes de lectures par lignée ---
distributionComptes <- function(import = IMPORT) {
  res <- list()
  for (cle in names(import$brut)) {
    long   <- import$brut[[cle]]
    tot    <- tapply(long$Reads, long$ID, sum)

    res[[length(res) + 1]] <- data.frame(
      serie = sub("__.*$", "", cle), espece = sub("^.*__", "", cle),
      n_lignees = length(tot),
      n_1_lecture   = sum(tot == 1),
      n_2_lectures  = sum(tot == 2),
      n_moins_de_5  = sum(tot < 5),
      n_moins_de_10 = sum(tot < 10),
      n_10_et_plus  = sum(tot >= 10),
      pct_moins_de_5 = 100 * sum(tot < 5) / length(tot),
      mediane_lectures = median(tot),
      stringsAsFactors = FALSE)
  }
  do.call(rbind, res)
}

COMPTES <- distributionComptes()
write.csv(COMPTES, file.path(DIR_TABLES, "qc_salmonella_distribution_comptes.csv"),
          row.names = FALSE)

log_msg("A. LIGNÉES À MOINS DE 5 LECTURES SUR TOUTE LA SÉRIE")
for (esp in ESPECES) {
  s <- COMPTES[COMPTES$espece == esp, ]
  if (!nrow(s)) next
  log_msg("   ", esp, " : ", round(median(s$pct_moins_de_5), 1),
          " % des lignées  (médiane des comptes : ",
          median(s$mediane_lectures), " lectures)")
}

# --- B. quel filtre est limitant ? ---
filtreLimitant <- function(import = IMPORT) {
  res <- list()
  for (cle in names(import$reshaped)) {
    tf   <- import$reshaped[[cle]]
    fmax <- tapply(tf$value, tf$ID, max)
    npts <- tapply(tf$value, tf$ID, function(v) sum(v > 0))

    a <- fmax > DOBLIN_SEUIL_FREQ
    b <- npts >= DOBLIN_MIN_POINTS

    res[[length(res) + 1]] <- data.frame(
      serie = sub("__.*$", "", cle), espece = sub("^.*__", "", cle),
      n_total = length(fmax),
      passe_freq_seule  = sum(a & !b),
      passe_points_seul = sum(b & !a),
      passe_les_deux    = sum(a & b),
      passe_aucun       = sum(!a & !b),
      limitant = if (sum(a & !b) > sum(b & !a)) "points" else "frequence",
      stringsAsFactors = FALSE)
  }
  do.call(rbind, res)
}

LIMITANT <- filtreLimitant()
write.csv(LIMITANT, file.path(DIR_TABLES, "qc_salmonella_filtre_limitant.csv"),
          row.names = FALSE)

log_msg("")
log_msg("B. QUEL FILTRE RETIRE LE PLUS ?")
for (esp in ESPECES) {
  s <- LIMITANT[LIMITANT$espece == esp, ]
  if (!nrow(s)) next
  log_msg("   ", esp, " : limitant = ",
          names(sort(table(s$limitant), decreasing = TRUE))[1],
          "  |  freq seule ", round(median(s$passe_freq_seule)),
          " | points seul ", round(median(s$passe_points_seul)),
          " | les deux ", round(median(s$passe_les_deux)))
}

# --- C. sensibilité aux deux paramètres ---
sensibilite <- function(import = IMPORT,
                        pts = 3:7,
                        freqs = c(1e-6, 5e-6, 1e-5, 5e-5, 1e-4)) {
  res <- list()
  for (cle in names(import$reshaped)) {
    tf   <- import$reshaped[[cle]]
    fmax <- tapply(tf$value, tf$ID, max)
    npts <- tapply(tf$value, tf$ID, function(v) sum(v > 0))
    n_dispo <- length(unique(tf$variable))

    for (p in pts) {
      if (p > n_dispo) next
      for (f in freqs) {
        res[[length(res) + 1]] <- data.frame(
          serie = sub("__.*$", "", cle), espece = sub("^.*__", "", cle),
          min_points = p, seuil_freq = f,
          n_retenu = sum(fmax > f & npts >= p),
          stringsAsFactors = FALSE)
      }
    }
  }
  do.call(rbind, res)
}

SENS <- sensibilite()
write.csv(SENS, file.path(DIR_TABLES, "qc_salmonella_sensibilite.csv"),
          row.names = FALSE)

log_msg("")
log_msg("C. SENSIBILITÉ — médiane des lignées retenues, seuil 1e-5")
for (esp in ESPECES) {
  s <- SENS[SENS$espece == esp & SENS$seuil_freq == 1e-5, ]
  if (!nrow(s)) next
  agg <- tapply(s$n_retenu, s$min_points, median)
  log_msg("   ", esp, " : ",
          paste(paste0(names(agg), " pts = ", format(round(agg), big.mark = " ")),
                collapse = "  |  "))
}

log_msg("")
log_msg("   à ", DOBLIN_MIN_POINTS, " points, effet du seuil de fréquence")
for (esp in ESPECES) {
  s <- SENS[SENS$espece == esp & SENS$min_points == DOBLIN_MIN_POINTS, ]
  if (!nrow(s)) next
  agg <- tapply(s$n_retenu, s$seuil_freq, median)
  log_msg("   ", esp, " : ",
          paste(paste0(format(as.numeric(names(agg)), scientific = TRUE),
                       " = ", format(round(agg), big.mark = " ")),
                collapse = "  |  "))
}

# --- D. le clustering a-t-il fragmenté ? ---

voisinsDistance1 <- function(centres, ids_retenus) {

  centres <- centres[centres$ID %in% ids_retenus, ]
  centres <- centres[!duplicated(centres$Center), ]
  seqs <- centres$Center
  if (length(seqs) < 2) return(data.frame())

  index <- new.env(hash = TRUE, parent = emptyenv())
  for (i in seq_along(seqs)) assign(seqs[i], i, envir = index)

  bases <- c("A", "C", "G", "T")
  paires <- list()

  for (i in seq_along(seqs)) {
    ch <- strsplit(seqs[i], "")[[1]]
    for (pos in seq_along(ch)) {
      orig <- ch[pos]
      for (b in bases) {
        if (b == orig) next
        ch[pos] <- b
        j <- mget(paste0(ch, collapse = ""), envir = index,
                  ifnotfound = list(NULL))[[1]]
        if (!is.null(j) && j > i) paires[[length(paires) + 1]] <- c(i, j)
      }
      ch[pos] <- orig
    }
  }

  data.frame(n_sequences = length(seqs),
             n_paires_distance1 = length(paires),
             pct_impliquees = if (length(paires))
               100 * length(unique(unlist(paires))) / length(seqs) else 0,
             stringsAsFactors = FALSE)
}

log_msg("")
log_msg("D. FRAGMENTATION DU CLUSTERING")
log_msg("   séquences consensus séparées par une seule substitution")

frag <- list()
for (cle in names(IMPORT$reshaped)) {
  tf   <- IMPORT$reshaped[[cle]]
  fmax <- tapply(tf$value, tf$ID, max)
  ids  <- names(fmax)[fmax > DOBLIN_SEUIL_FREQ]

  centres <- IMPORT$centres[[cle]]
  if (is.null(centres) || length(ids) < 2) next

  r <- voisinsDistance1(centres, ids)
  if (!nrow(r)) next
  r$serie  <- sub("__.*$", "", cle)
  r$espece <- sub("^.*__", "", cle)
  frag[[cle]] <- r
}

FRAGMENTATION <- do.call(rbind, frag)
rownames(FRAGMENTATION) <- NULL

if (!is.null(FRAGMENTATION) && nrow(FRAGMENTATION) > 0) {
  write.csv(FRAGMENTATION,
            file.path(DIR_TABLES, "qc_salmonella_fragmentation.csv"),
            row.names = FALSE)
  for (esp in ESPECES) {
    s <- FRAGMENTATION[FRAGMENTATION$espece == esp, ]
    if (!nrow(s)) next
    log_msg("   ", esp, " : ", round(median(s$pct_impliquees), 2),
            " % des séquences ont un voisin à une substitution",
            "  (médiane de ", round(median(s$n_paires_distance1)), " paires)")
  }
  log_msg("")
  log_msg("   Lecture : un pourcentage élevé chez Salmonella et faible chez")
  log_msg("   E. coli indiquerait une fragmentation faute de profondeur. Des")
  log_msg("   valeurs comparables écartent cette explication.")
}

# --- E. figure ---
s <- SENS[SENS$seuil_freq == DOBLIN_SEUIL_FREQ, ]
agg <- aggregate(n_retenu ~ espece + min_points, data = s, FUN = median)

p <- ggplot(agg, aes(x = min_points, y = n_retenu, colour = espece)) +
  geom_line(linewidth = 1) + geom_point(size = 3) +
  geom_vline(xintercept = DOBLIN_MIN_POINTS, linetype = "dashed") +
  scale_y_log10() +
  scale_colour_manual(values = especes.colors, labels = ESPECES_LABELS) +
  labs(x = "nombre minimal de points de détection", y = "lignées retenues",
       colour = NULL,
       title = "Effet du filtre de persistance",
       subtitle = paste("Trait pointillé : valeur actuelle.",
                        "Une pente forte signifie que le seuil coupe dans le vif.")) +
  theme_Publication(base_size = 11, aspect.ratio = 0.7)

ggsave(file.path(DIR_FIGURES, "qc_salmonella_sensibilite.pdf"), p,
       width = 8, height = 6)

log_msg("")
log_msg("écrit : ", file.path(DIR_TABLES, "qc_salmonella_sensibilite.csv"))
log_end()
