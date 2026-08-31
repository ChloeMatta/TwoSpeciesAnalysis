# Importe les tables de clustering combinées et les remet au format long.
# Adapté de L. Gauthier et M. Gencel, 1_intersection/1_importReshape.R.

if (!exists("reshapeDF") || !exists("mapTime")) {
  stop("Charger d'abord 0_config/0_config.R")
}

log_start("1_importReshape")

# --- lecture d'un fichier bartender ---
importBartender <- function(chemin, serie = NULL, garder_centres = TRUE) {

  assert(file.exists(chemin), paste("fichier introuvable :", chemin))

  raw <- readr::read_csv(chemin, show_col_types = FALSE, progress = FALSE)

  cols_tp <- grep("^time_point_[0-9]+$", names(raw), value = TRUE)
  cols_tp <- cols_tp[order(as.integer(sub("time_point_", "", cols_tp)))]

  assert(length(cols_tp) > 0,
         paste("aucune colonne time_point_N dans", basename(chemin)))

  assert(length(cols_tp) == length(TIMEPOINTS),
         paste0(basename(chemin), " : ", length(cols_tp),
                " points temporels, ", length(TIMEPOINTS), " attendus (",
                paste(TIMEPOINTS, collapse = ", "), ").\n",
                "Vérifier TIMEPOINTS dans bash/config.sh et 0_config.R, ",
                "puis data/combined/MANIFEST.tsv."))

  assert("Cluster.ID" %in% names(raw),
         paste("colonne Cluster.ID absente de", basename(chemin)))

  # --- Exclusions de points temporels --------------------------------------
  labels <- TIMEPOINTS[as.integer(sub("time_point_", "", cols_tp))]
  exclus <- character(0)

  if (!is.null(serie) && exists("QC_EXCLUSIONS") && length(QC_EXCLUSIONS) > 0) {
    a_retirer <- paste(serie, labels, sep = "_") %in% QC_EXCLUSIONS
    if (any(a_retirer)) {
      exclus  <- labels[a_retirer]
      cols_tp <- cols_tp[!a_retirer]
      labels  <- labels[!a_retirer]
      log_msg("    exclusion QC : ", paste(exclus, collapse = ", "),
              " (reste ", length(cols_tp), " points)")
    }
  }

  assert(length(cols_tp) >= 2,
         paste(basename(chemin), ": moins de 2 points après exclusions"))

  centres <- if (garder_centres && "Center" %in% names(raw)) {
    data.frame(ID = raw$Cluster.ID, Center = raw$Center,
               stringsAsFactors = FALSE)
  } else NULL

  long <- data.table::melt(
    data.table::as.data.table(raw[, c("Cluster.ID", cols_tp)]),
    id.vars = "Cluster.ID", measure.vars = cols_tp,
    variable.name = "tp_col", value.name = "Reads")

  long[, Time := mapTime(TIMEPOINTS[as.integer(sub("time_point_", "", tp_col))])]
  long <- as.data.frame(long[, .(ID = Cluster.ID, Time, Reads)])

  long$Reads[is.na(long$Reads)] <- 0

  assert(all(long$Reads >= 0), paste("comptes négatifs dans", basename(chemin)))
  assert(sum(long$Reads) > 0, paste("fichier entièrement nul :", basename(chemin)))

  attr(long, "centres") <- centres
  attr(long, "fichier") <- chemin
  attr(long, "exclus")  <- exclus
  attr(long, "points")  <- labels
  long
}

# --- inventaire des séries ---
listerSeries <- function(dir_combined = DIR_COMBINED) {

  assert(dir.exists(dir_combined),
         paste("dossier introuvable :", dir_combined,
               "\nLancer d'abord la chaîne bash."))

  fichiers <- list.files(dir_combined, pattern = "_combined_cluster\\.csv$",
                         recursive = TRUE, full.names = TRUE)

  assert(length(fichiers) > 0,
         paste("aucun fichier *_combined_cluster.csv dans", dir_combined))

  base   <- basename(fichiers)
  serie  <- sub("__.*$", "", base)
  espece <- sub("^.*__", "", sub("_combined_cluster\\.csv$", "", base))

  df <- data.frame(serie = serie, espece = espece, fichier = fichiers,
                   stringsAsFactors = FALSE)

  parts <- strsplit(df$serie, "_", fixed = TRUE)
  df$condition <- vapply(parts, function(p) p[1], character(1))
  df$culture   <- vapply(parts, function(p) p[2], character(1))
  df$replicat  <- vapply(parts, function(p) p[3], character(1))

  inconnues <- !(df$condition %in% CONDITIONS) | !(df$culture %in% CULTURES)
  assert(!any(inconnues),
         paste("série(s) au nom non reconnu :",
               paste(unique(df$serie[inconnues]), collapse = ", ")))

  # --- Monocultures : seule l'espèce attendue est de la matière d'analyse ---
  df$combinaison <- paste(df$condition, df$culture, sep = "_")
  attendue <- ESPECE_ATTENDUE[df$combinaison]
  a_ecarter <- !is.na(attendue) & df$espece != attendue

  if (any(a_ecarter)) {
    log_msg(sum(a_ecarter), " fichier(s) écarté(s) : espèce absente du plan")
    for (i in which(a_ecarter)) {
      log_msg("    ", df$serie[i], " / ", df$espece[i],
              "  (monoculture de ", ESPECES_LABELS[[attendue[i]]], ")")
    }
    df <- df[!a_ecarter, ]
  }

  df[order(df$condition, df$culture, df$replicat, df$espece), ]
}

# --- import et reshape de toutes les séries ---
importerTout <- function(dir_combined = DIR_COMBINED) {

  inventaire <- listerSeries(dir_combined)
  log_msg(nrow(inventaire), " fichier(s) à importer")

  brut     <- list()
  reshaped <- list()
  centres  <- list()
  resume   <- list()

  for (i in seq_len(nrow(inventaire))) {

    serie <- inventaire$serie[i]
    cle   <- paste(serie, inventaire$espece[i], sep = "__")

    long <- importBartender(inventaire$fichier[i], serie = serie)
    tf   <- reshapeDF(long)          # <- fonction de la référence, inchangée

    sommes <- tapply(tf$value, tf$variable, sum)
    assert(all(abs(sommes - 1) < 1e-6),
           paste0(cle, " : les fréquences ne somment pas à 1 aux points ",
                  paste(names(sommes)[abs(sommes - 1) >= 1e-6], collapse = ", "),
                  ". Point temporel vide ?"))

    brut[[cle]]     <- long
    reshaped[[cle]] <- tf
    centres[[cle]]  <- attr(long, "centres")

    exclus <- attr(long, "exclus")

    resume[[cle]] <- data.frame(
      serie = serie, espece = inventaire$espece[i],
      condition = inventaire$condition[i],
      culture   = inventaire$culture[i],
      replicat  = inventaire$replicat[i],
      n_lignees = length(unique(long$ID)),
      n_points  = length(unique(long$Time)),
      points    = paste(attr(long, "points"), collapse = " "),
      exclus_qc = if (length(exclus)) paste(exclus, collapse = " ") else "",
      lectures  = sum(long$Reads),
      freq_max  = max(tf$max),
      stringsAsFactors = FALSE)

    log_msg("  ", cle, " : ", format(length(unique(long$ID)), big.mark = " "),
            " lignées, ", length(unique(long$Time)), " points, ",
            format(sum(long$Reads), big.mark = " "), " lectures")
  }

  resume <- do.call(rbind, resume)
  rownames(resume) <- NULL

  list(brut = brut, reshaped = reshaped, centres = centres,
       resume = resume, inventaire = inventaire)
}

# --- exécution ---
if (!exists("IMPORT_RUN")) IMPORT_RUN <- TRUE

if (isTRUE(IMPORT_RUN)) {

  IMPORT <- importerTout()

  saveRDS(IMPORT, file.path(DIR_INTERIM, "01_import.rds"))

  write.csv(IMPORT$resume,
            file.path(DIR_TABLES, "01_resume_import.csv"), row.names = FALSE)

  assert(nrow(IMPORT$resume) > 0, "aucune série importée")

  n_series <- length(unique(IMPORT$resume$serie))
  if (n_series != N_SERIES_ATTENDU) {
    log_msg("[ATTENTION] ", n_series, " séries importées, ",
            N_SERIES_ATTENDU, " attendues")
  }

  n_attendu <- 3 * 3 * 2 + 2 * 3
  if (nrow(IMPORT$resume) != n_attendu) {
    log_msg("[ATTENTION] ", nrow(IMPORT$resume), " fichiers importés, ",
            n_attendu, " attendus")
  }

  log_msg("séries importées   : ", n_series)
  log_msg("fichiers importés  : ", nrow(IMPORT$resume), " (attendu ", n_attendu, ")")
  log_msg("avec exclusion QC  : ", sum(IMPORT$resume$exclus_qc != ""))
  log_msg("lignées totales    : ",
          format(sum(IMPORT$resume$n_lignees), big.mark = " "))
  log_msg("écrit : ", file.path(DIR_INTERIM, "01_import.rds"))
  log_end()

  reshaped <- IMPORT$reshaped
}
