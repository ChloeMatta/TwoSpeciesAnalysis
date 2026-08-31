# Index hopping, lignées réelles ou erreurs de séquençage ?

T_MODULE <- Sys.time()
if (!exists("log_msg"))   log_msg   <- function(...) cat(..., "\n", sep = "")
if (!exists("log_start")) log_start <- function(x) log_msg("\n=== ", x, " ===")

.dir <- function(nom, defaut) {
  if (exists(nom)) get(nom) else {
    dir.create(defaut, recursive = TRUE, showWarnings = FALSE); defaut }
}
D_TABLES <- .dir("DIR_TABLES", file.path("results", "tables"))

if (!exists("IMPORT")) stop("IMPORT absent : lancer via run1.R")
if (is.null(IMPORT$brut)) stop("IMPORT$brut absent")

RACINE <- if (exists("PROJECT_ROOT")) PROJECT_ROOT else "."
SEUIL_ABONDANT <- 100   # lectures ; en-deca on ne conclut rien

log_start("0_qc_9 — origine des lignées hors inoculum")

# --- les bibliothèques plasmidiques ---
lireBib <- function(echantillon, espece) {
  motif <- paste0("^", echantillon, "__", espece, "_cluster_cluster\\.csv$")
  dir_c <- file.path(RACINE, "data", "03_bartender", echantillon, "02_cluster")
  f <- list.files(dir_c, pattern = motif, full.names = TRUE)
  if (!length(f)) {
    log_msg("   [absent] ", file.path(dir_c, paste0(echantillon, "__", espece, "...")))
    return(NULL)
  }
  d <- read.csv(f[1], stringsAsFactors = FALSE)
  col_c <- grep("^Center$", names(d), value = TRUE)
  col_n <- grep("^time_point_1$", names(d), value = TRUE)
  if (!length(col_c)) { log_msg("   [format inattendu] ", f[1]); return(NULL) }
  out <- data.frame(Center = as.character(d[[col_c]]),
                    lib_reads = if (length(col_n)) as.numeric(d[[col_n]]) else NA_real_,
                    stringsAsFactors = FALSE)
  out <- out[!duplicated(out$Center), ]
  log_msg("   ", echantillon, " / ", espece, " : ",
          format(nrow(out), big.mark = " "), " sequences")
  out
}

log_msg(""); log_msg("1. BIBLIOTHÈQUES PLASMIDIQUES")
BIB <- list(ecoli      = lireBib("PA_Barcode", "ecoli"),
            salmonella = lireBib("KP_Barcode", "salmonella"))

if (all(vapply(BIB, is.null, logical(1))))
  stop("aucune bibliotheque lisible : verifier RACINE et les chemins")

# --- table des lignées hors inoculum ---
log_msg(""); log_msg("2. EXTRACTION DES LIGNÉES HORS INOCULUM")

.centre <- function(cle, d) {
  if ("Center" %in% names(d)) return(as.character(d$Center))
  m <- IMPORT$centres[[cle]]
  if (is.null(m)) stop("ni Center ni centres pour ", cle)
  as.character(m$Center)[match(as.character(d$ID), as.character(m$ID))]
}

lignes <- list()
for (cle in names(IMPORT$brut)) {
  d <- IMPORT$brut[[cle]]
  d$Time  <- as.numeric(as.character(d$Time))
  d$Reads <- as.numeric(d$Reads)
  d <- d[d$Reads > 0, ]
  if (!nrow(d)) next
  d$Center <- .centre(cle, d)

  espece  <- sub("^.*__", "", cle)
  serie   <- sub("__.*$", "", cle)
  ids_t0  <- unique(d$ID[d$Time == 0])

  post <- d[d$Time > 0, ]
  n_pts <- tapply(post$Time, post$Center, function(v) length(unique(v)))

  for (t in sort(unique(post$Time))) {
    x <- post[post$Time == t, ]
    hors <- x[!(x$ID %in% ids_t0), ]
    if (!nrow(hors)) next
    lignes[[length(lignes) + 1L]] <- data.frame(
      serie = serie, espece = espece, temps = t,
      Center = hors$Center, Reads = hors$Reads,
      n_points_post = as.integer(n_pts[hors$Center]),
      total_reads_point = sum(x$Reads),
      stringsAsFactors = FALSE)
  }
}
H <- do.call(rbind, lignes)
if (is.null(H) || !nrow(H)) stop("aucune lignee hors inoculum trouvee")
log_msg("   ", format(nrow(H), big.mark = " "), " observations")

# --- TEST 1 — présence dans la bibliothèque ---
log_msg(""); log_msg("3. TEST 1 — présence dans la bibliothèque plasmidique")

H$dans_bib  <- NA
H$lib_reads <- NA_real_
for (esp in names(BIB)) {
  b <- BIB[[esp]]; if (is.null(b)) next
  i <- H$espece == esp
  j <- match(H$Center[i], b$Center)
  H$dans_bib[i]  <- !is.na(j)
  H$lib_reads[i] <- b$lib_reads[j]
}

log_msg(sprintf("   %-11s %5s %14s %14s", "espece", "temps",
                "% seq en bib", "% lectures en bib"))
for (esp in unique(H$espece)) {
  for (t in sort(unique(H$temps[H$espece == esp]))) {
    s <- H[H$espece == esp & H$temps == t, ]
    if (!nrow(s)) next
    log_msg(sprintf("   %-11s %5s %13.1f%% %13.1f%%", esp, t,
                    100 * mean(s$dans_bib, na.rm = TRUE),
                    100 * sum(s$Reads[s$dans_bib], na.rm = TRUE) / sum(s$Reads)))
  }
  log_msg("")
}

# --- TEST 2 — corrélation avec l'abondance en bibliothèque ---
log_msg("4. TEST 2 — abondance dans l'échantillon vs dans la bibliothèque")
log_msg("   (Spearman ; positif = signature d'index hopping)")

for (esp in unique(H$espece)) {
  for (t in sort(unique(H$temps[H$espece == esp]))) {
    s <- H[H$espece == esp & H$temps == t &
             H$dans_bib %in% TRUE & !is.na(H$lib_reads) &
             H$Reads >= SEUIL_ABONDANT, ]
    if (nrow(s) < 20) next
    r <- suppressWarnings(cor(s$Reads, s$lib_reads, method = "spearman"))
    log_msg(sprintf("   %-11s temps %-3s  rho = %+.3f   (n = %d)", esp, t, r, nrow(s)))
  }
}

# --- TEST 3 — cohérence temporelle ---
log_msg(""); log_msg("5. TEST 3 — sur combien de points la lignée est-elle vue ?")
log_msg("   Lignées hors inoculum d'au moins ", SEUIL_ABONDANT, " lectures.")
log_msg("   Sporadique (1 point) = hopping ; persistante = lignée réelle.")

A <- H[H$Reads >= SEUIL_ABONDANT, ]
if (nrow(A)) {
  log_msg("")
  log_msg(sprintf("   %-11s %8s %10s %10s %10s", "espece", "n", "1 point",
                  ">= 3 pts", ">= 4 pts"))
  for (esp in unique(A$espece)) {
    u <- unique(A[A$espece == esp, c("serie", "Center", "n_points_post")])
    log_msg(sprintf("   %-11s %8d %9.1f%% %9.1f%% %9.1f%%", esp, nrow(u),
                    100 * mean(u$n_points_post == 1),
                    100 * mean(u$n_points_post >= 3),
                    100 * mean(u$n_points_post >= 4)))
  }
  log_msg("")
  log_msg("   Référence — mêmes proportions chez les lignées PRÉSENTES à T0 :")
  ref <- list()
  for (cle in names(IMPORT$brut)) {
    d <- IMPORT$brut[[cle]]
    d$Time <- as.numeric(as.character(d$Time)); d$Reads <- as.numeric(d$Reads)
    d <- d[d$Reads > 0, ]; if (!nrow(d)) next
    d$Center <- .centre(cle, d)
    ids_t0 <- unique(d$ID[d$Time == 0])
    post <- d[d$Time > 0 & d$ID %in% ids_t0, ]
    if (!nrow(post)) next
    np <- tapply(post$Time, post$Center, function(v) length(unique(v)))
    mx <- tapply(post$Reads, post$Center, max)
    g <- names(mx)[mx >= SEUIL_ABONDANT]
    if (!length(g)) next
    ref[[length(ref) + 1L]] <- data.frame(
      espece = sub("^.*__", "", cle), Center = g,
      n_points_post = as.integer(np[g]), stringsAsFactors = FALSE)
  }
  R <- do.call(rbind, ref)
  for (esp in unique(R$espece))
    log_msg(sprintf("   %-11s %8d %9.1f%% %9.1f%% %9.1f%%", esp,
                    sum(R$espece == esp),
                    100 * mean(R$n_points_post[R$espece == esp] == 1),
                    100 * mean(R$n_points_post[R$espece == esp] >= 3),
                    100 * mean(R$n_points_post[R$espece == esp] >= 4)))
}

# --- écriture ---
write.csv(H, file.path(D_TABLES, "qc_origine_hors_inoculum.csv"), row.names = FALSE)

RESUME <- do.call(rbind, lapply(split(H, list(H$espece, H$temps), drop = TRUE),
  function(s) data.frame(
    espece = s$espece[1], temps = s$temps[1],
    n_obs = nrow(s),
    pct_seq_en_bib = round(100 * mean(s$dans_bib, na.rm = TRUE), 2),
    pct_lect_en_bib = round(100 * sum(s$Reads[s$dans_bib], na.rm = TRUE) / sum(s$Reads), 2),
    pct_lect_du_point = round(100 * sum(s$Reads) / s$total_reads_point[1], 2),
    stringsAsFactors = FALSE)))
write.csv(RESUME, file.path(D_TABLES, "qc_origine_hors_inoculum_resume.csv"),
          row.names = FALSE)

log_msg(""); log_msg("écrit : qc_origine_hors_inoculum.csv + _resume.csv")
log_msg("")
log_msg("   Test 1 faible          -> erreurs de sequencage")
log_msg("   Test 1 fort + Test 2 + -> index hopping depuis la bibliotheque")
log_msg("   Test 1 fort + Test 3 + -> lignees reelles manquees a T0")

if (exists("log_end")) tryCatch(log_end(T_MODULE), error = function(e) NULL)
