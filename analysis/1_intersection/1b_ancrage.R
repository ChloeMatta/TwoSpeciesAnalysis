# Ancrage sur T0 — définition unique, appliquée une fois pour toutes.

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

F_IMPORT <- file.path(D_INTERIM, "01_import.rds")
F_BACKUP <- file.path(D_INTERIM, "01_import_avant_ancrage.rds")
F_ANCRE  <- file.path(D_INTERIM, "01_import_ancre.rds")

log_start("1b — ancrage sur T0, séquences et reshaped")

X <- readRDS(F_IMPORT)
if (is.null(X$brut))    stop("IMPORT$brut absent")
if (is.null(X$centres)) stop("IMPORT$centres absent")

log_msg(length(X$brut), " series | objets : ", paste(names(X), collapse = ", "))

# --- rattachement des séquences ---
log_msg(""); log_msg("1. RATTACHEMENT DES SÉQUENCES")

brut <- list(); manquants <- list()
for (cle in names(X$brut)) {
  d <- X$brut[[cle]]
  d$Time  <- as.numeric(as.character(d$Time))
  d$ID    <- as.character(d$ID)
  d$Reads <- as.numeric(d$Reads)
  m <- X$centres[[cle]]; if (is.null(m)) stop("centres absents pour ", cle)
  m$ID <- as.character(m$ID)
  d$Center <- m$Center[match(d$ID, m$ID)]
  n_na <- sum(is.na(d$Center))
  if (n_na > 0) manquants[[length(manquants) + 1L]] <- data.frame(
    serie = cle, n = n_na, pct = round(100 * n_na / nrow(d), 3),
    stringsAsFactors = FALSE)
  brut[[cle]] <- d
}
if (length(manquants)) {
  M <- do.call(rbind, manquants)
  for (i in seq_len(nrow(M)))
    log_msg(sprintf("   ATTENTION %-26s %d lignes sans sequence (%.3f %%)",
                    M$serie[i], M$n[i], M$pct[i]))
  if (max(M$pct) > 1) stop("plus de 1 % d'identifiants sans sequence")
} else log_msg("   toutes les lignes ont une sequence")

amb <- sum(vapply(brut, function(d) {
  u <- unique(d[, c("ID", "Center")]); sum(duplicated(u$Center)) }, numeric(1)))
log_msg("   sequences portees par plusieurs identifiants : ", amb)

# --- ancrage de $brut ---
log_msg(""); log_msg("2. ANCRAGE DE $brut")

ancre <- list(); bilan <- list()
for (cle in names(brut)) {
  d <- brut[[cle]]; d <- d[d$Reads > 0, ]
  ids_t0 <- unique(d$ID[d$Time == 0])
  a <- d[d$ID %in% ids_t0, ]
  ancre[[cle]] <- a
  for (t in sort(unique(d$Time))) {
    nb <- sum(d$Time == t); na_ <- sum(a$Time == t)
    rb <- sum(d$Reads[d$Time == t]); ra <- sum(a$Reads[a$Time == t])
    bilan[[length(bilan) + 1L]] <- data.frame(
      serie = sub("__.*$", "", cle), espece = sub("^.*__", "", cle), temps = t,
      n_avant = nb, n_apres = na_,
      pct_lignees_gardees  = if (nb) round(100 * na_ / nb, 2) else NA,
      reads_avant = rb, reads_apres = ra,
      pct_lectures_gardees = if (rb) round(100 * ra / rb, 2) else NA,
      stringsAsFactors = FALSE)
  }
}
B <- do.call(rbind, bilan)
write.csv(B, file.path(D_TABLES, "ancrage_bilan.csv"), row.names = FALSE)

tps <- sort(unique(B$temps))
log_msg("   % de LECTURES conservees, medianes par espece")
log_msg(sprintf("   %-12s%s", "espece",
                paste(sprintf("%9s", paste0("D", tps)), collapse = "")))
for (esp in sort(unique(B$espece))) {
  v <- vapply(tps, function(t)
    median(B$pct_lectures_gardees[B$espece == esp & B$temps == t], na.rm = TRUE),
    numeric(1))
  log_msg(sprintf("   %-12s%s", esp, paste(sprintf("%8.1f%%", v), collapse = "")))
}
med_prec <- median(B$pct_lectures_gardees[B$temps %in% c(1, 2, 3)], na.rm = TRUE)
log_msg(sprintf("   mediane a D1-D3 : %.1f %%   %s", med_prec,
                if (med_prec > 99) "OK — l'ancrage ne coupe rien avant D6"
                else "A EXAMINER"))

# --- ancrage de $reshaped — avec renormalisation ---
log_msg(""); log_msg("3. ANCRAGE DE $reshaped")

reshaped_ancre <- NULL
if (is.null(X$reshaped)) {
  log_msg("   $reshaped absent — rien a faire")
} else {

  reshaped_ancre <- list(); ctrl <- list()

  for (cle in names(X$reshaped)) {

    tf <- X$reshaped[[cle]]
    if (is.null(tf) || !nrow(tf)) next
    tf$ID <- as.character(tf$ID)

    ids_ok <- unique(ancre[[cle]]$ID)
    if (is.null(ids_ok)) { reshaped_ancre[[cle]] <- tf; next }

    t2 <- tf[tf$ID %in% ids_ok, ]
    if (!nrow(t2)) next

    t2$.tps <- as.numeric(as.character(t2$variable))
    s <- tapply(t2$value, t2$.tps, sum)
    t2$value <- t2$value / as.numeric(s[as.character(t2$.tps)])

    ordre_t <- sort(unique(t2$.tps))
    t_deb <- ordre_t[1]; t_fin <- ordre_t[length(ordre_t)]
    agg <- function(f) {
      v <- tapply(t2$value, t2$ID, f); v[match(t2$ID, names(v))] }
    if ("max"   %in% names(t2)) t2$max   <- agg(max)
    if ("mean"  %in% names(t2)) t2$mean  <- agg(mean)
    if ("start" %in% names(t2)) {
      v <- t2$value[t2$.tps == t_deb]; names(v) <- t2$ID[t2$.tps == t_deb]
      t2$start <- as.numeric(v[match(t2$ID, names(v))]); t2$start[is.na(t2$start)] <- 0
    }
    if ("final" %in% names(t2)) {
      v <- t2$value[t2$.tps == t_fin]; names(v) <- t2$ID[t2$.tps == t_fin]
      t2$final <- as.numeric(v[match(t2$ID, names(v))]); t2$final[is.na(t2$final)] <- 0
    }
    t2$.tps <- NULL
    reshaped_ancre[[cle]] <- t2

    ctrl[[length(ctrl) + 1L]] <- data.frame(
      serie = cle, n_avant = length(unique(tf$ID)),
      n_apres = length(unique(t2$ID)),
      somme_min = min(tapply(t2$value, as.character(t2$variable), sum)),
      somme_max = max(tapply(t2$value, as.character(t2$variable), sum)),
      stringsAsFactors = FALSE)
  }

  C <- do.call(rbind, ctrl)
  log_msg("   ", length(reshaped_ancre), " series ancrees | lignees ",
          format(median(C$n_avant), big.mark = " "), " -> ",
          format(median(C$n_apres), big.mark = " "), " (mediane)")
  log_msg(sprintf("   controle de renormalisation : sommes par point entre %.6f et %.6f",
                  min(C$somme_min), max(C$somme_max)))
  if (abs(min(C$somme_min) - 1) > 1e-6 || abs(max(C$somme_max) - 1) > 1e-6)
    stop("les frequences ne somment pas a 1 : renormalisation fautive")
  log_msg("   OK — toutes les frequences somment a 1")
}

# --- écriture ---
if (!file.exists(F_BACKUP)) {
  file.copy(F_IMPORT, F_BACKUP)
  log_msg(""); log_msg("sauvegarde : ", basename(F_BACKUP))
} else log_msg("")

X$brut  <- brut
X$ancre <- ancre
X$ancre_bilan <- B
if (!is.null(reshaped_ancre)) X$reshaped_ancre <- reshaped_ancre
saveRDS(X, F_IMPORT)
log_msg("01_import.rds enrichi")

Y <- X
Y$brut <- ancre
if (!is.null(reshaped_ancre)) Y$reshaped <- reshaped_ancre
Y$ancre <- NULL; Y$reshaped_ancre <- NULL
Y$ancrage <- TRUE
saveRDS(Y, F_ANCRE)
log_msg("01_import_ancre.rds ecrit — jeu de remplacement pret a l'emploi")

log_msg("")
log_msg("POUR PRODUIRE LES FIGURES ANCREES, SANS MODIFIER AUCUN MODULE")
log_msg("")
log_msg("   Rscript -e 'source(\"0_config/0_config.R\"); \\")
log_msg("     IMPORT <- readRDS(file.path(DIR_INTERIM, \"01_import_ancre.rds\")); \\")
log_msg("     source(\"2_dynamics/1_plotDynamics.R\")'")
log_msg("")
log_msg("   Idem pour 3_diversity/1_calculateDiversity.R et /2_plotDiversity.R.")
log_msg("   Reversible : recharger 01_import.rds redonne le jeu non ancre.")
log_msg("")
log_msg("   ATTENTION : les figures ecraseront celles du jeu non ancre.")
log_msg("   Les sauvegarder avant si tu veux garder la comparaison.")

if (exists("log_end")) {
  ok <- tryCatch({ log_end(T_MODULE); TRUE }, error = function(e) FALSE)
  if (!ok) tryCatch(log_end(), error = function(e)
    log_msg("terminé en ",
            round(difftime(Sys.time(), T_MODULE, units = "secs")), " s"))
} else {
  log_msg("terminé en ",
          round(difftime(Sys.time(), T_MODULE, units = "secs")), " s")
}
