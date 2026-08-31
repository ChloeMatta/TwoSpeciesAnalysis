# Communauté synthétique : construction du modèle nul.

T_MODULE <- Sys.time()
set.seed(20260813)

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

library(ggplot2)

if (!exists("IMPORT")) IMPORT <- readRDS(file.path(D_INTERIM, "01_import.rds"))
SERIES <- if (is.list(IMPORT) && !is.null(IMPORT$brut)) IMPORT$brut else IMPORT

# --- paramètres ---
CIBLE_REELLE <- c("Lac_Co_R1", "Lac_Co_R2", "Lac_Co_R3")
SOURCE_SAL   <- c("Ace_Mono_R1", "Ace_Mono_R2", "Ace_Mono_R3")
SOURCE_ECO   <- c("Met_Mono_R1", "Met_Mono_R2", "Met_Mono_R3")
N_REECH      <- 9        # repliques re-echantillonnees du reel, cf. PIÈGE 2
ANCRER_T0    <- TRUE

# --- préparation ---
log_start("6_synthetic_1 — construction de la communauté synthétique")

.prep <- function(cle) {
  d <- SERIES[[cle]]
  if (is.null(d)) return(NULL)
  d$Time  <- as.numeric(as.character(d$Time))
  d$ID    <- as.character(d$ID)
  d$Reads <- as.numeric(d$Reads)
  d <- d[d$Reads > 0, ]
  if (ANCRER_T0) d <- d[d$ID %in% unique(d$ID[d$Time == 0]), ]
  d
}

tirer <- function(source, tps, profondeurs) {
  lignes <- list()
  for (j in seq_along(tps)) {
    m <- source[source$Time == tps[j], ]
    n <- round(profondeurs[j])
    if (!nrow(m) || n < 1) next
    tir <- as.numeric(stats::rmultinom(1, size = n, prob = m$Reads / sum(m$Reads)))
    g <- tir > 0
    if (!any(g)) next
    lignes[[length(lignes) + 1L]] <- data.frame(
      ID = m$ID[g], Time = tps[j], Reads = tir[g], stringsAsFactors = FALSE)
  }
  if (!length(lignes)) NULL else do.call(rbind, lignes)
}

tps_communs <- Reduce(intersect, lapply(
  c(paste0(CIBLE_REELLE, "__salmonella"), paste0(CIBLE_REELLE, "__ecoli"),
    paste0(SOURCE_SAL, "__salmonella"), paste0(SOURCE_ECO, "__ecoli")),
  function(k) { d <- .prep(k); if (is.null(d)) numeric(0) else
                sort(unique(d$Time)) }))
tps_communs <- sort(tps_communs)
log_msg("points temporels communs : ", paste0("D", tps_communs, collapse = " "))
if (!10 %in% tps_communs)
  log_msg("   D10 absent — attendu, Ace_Mono y est exclu au controle qualite")

# --- construction ---
synth <- list(); reel_reech <- list(); reel_obs <- list(); journal <- list()

for (cible in CIBLE_REELLE) {

  reels <- list(salmonella = .prep(paste0(cible, "__salmonella")),
                ecoli      = .prep(paste0(cible, "__ecoli")))
  if (any(vapply(reels, is.null, logical(1)))) next

  prof <- lapply(reels, function(d)
    vapply(tps_communs, function(t) sum(d$Reads[d$Time == t]), numeric(1)))

  log_msg(""); log_msg("   ", cible)
  for (esp in names(reels)) {
    reel_obs[[paste0(cible, "__", esp)]] <-
      reels[[esp]][reels[[esp]]$Time %in% tps_communs, ]
    log_msg(sprintf("      profondeur %-12s %s", esp,
                    paste(format(round(prof[[esp]]), big.mark = " "),
                          collapse = " ")))
  }

  for (r in seq_len(N_REECH)) for (esp in names(reels)) {
    d <- tirer(reels[[esp]], tps_communs, prof[[esp]])
    if (!is.null(d))
      reel_reech[[paste0("Reech_", sub("^Lac_Co_", "", cible), "_", r,
                         "__", esp)]] <- d
  }

  for (src_s in SOURCE_SAL) for (src_e in SOURCE_ECO) {

    monos <- list(salmonella = .prep(paste0(src_s, "__salmonella")),
                  ecoli      = .prep(paste0(src_e, "__ecoli")))
    if (any(vapply(monos, is.null, logical(1)))) next

    nom <- paste0("Synth_", sub("^Lac_Co_", "", cible), "_",
                  sub("^Ace_Mono_", "S", src_s), "_",
                  sub("^Met_Mono_", "E", src_e))

    for (esp in names(monos)) {
      d <- tirer(monos[[esp]], tps_communs, prof[[esp]])
      if (is.null(d)) next
      synth[[paste0(nom, "__", esp)]] <- d
      journal[[length(journal) + 1L]] <- data.frame(
        synthetique = nom, espece = esp, cible = cible,
        source = if (esp == "salmonella") src_s else src_e,
        n_lignees_source = length(unique(monos[[esp]]$ID)),
        n_lignees_synth = length(unique(d$ID)),
        reads_total = sum(d$Reads), stringsAsFactors = FALSE)
    }
  }
  log_msg("      ", N_REECH, " repliques du reel | ",
          sum(grepl(paste0("^Synth_", sub("^Lac_Co_", "", cible)),
                    names(synth))) / 2, " communautes synthetiques")
}

J <- do.call(rbind, journal)
write.csv(J, file.path(D_TABLES, "synth_construction.csv"), row.names = FALSE)
saveRDS(list(synth = synth, reel_reech = reel_reech, reel_obs = reel_obs,
             tps = tps_communs, ancre = ANCRER_T0, n_reech = N_REECH),
        file.path(D_INTERIM, "06_synthetique.rds"))

log_msg("")
log_msg(length(synth) / 2, " communautes synthetiques | ",
        length(reel_reech) / 2, " repliques du reel")

# --- vérifications ---
log_msg("")
log_msg("VÉRIFICATIONS DE CONSTRUCTION")

.n_lign <- function(l, t) length(unique(l$ID[l$Time == t]))
.cles <- function(liste, prefixe, cible, esp)
  grep(paste0("^", prefixe, "_", sub("^Lac_Co_", "", cible), "_.*__", esp, "$"),
       names(liste), value = TRUE)

ok_prof <- TRUE
for (cible in CIBLE_REELLE) for (esp in c("salmonella", "ecoli")) {
  reel <- reel_obs[[paste0(cible, "__", esp)]]
  if (is.null(reel)) next
  for (liste in list(synth, reel_reech)) {
    cles <- c(.cles(liste, "Synth", cible, esp), .cles(liste, "Reech", cible, esp))
    for (k in cles) for (t in tps_communs) {
      nr <- sum(reel$Reads[reel$Time == t])
      ns <- sum(liste[[k]]$Reads[liste[[k]]$Time == t])
      if (abs(ns - nr) > 1) ok_prof <- FALSE
    }
  }
}
log_msg("   (a) profondeur simulee = profondeur reelle : ",
        if (ok_prof) "OK" else "ECHEC")

log_msg("   (b) part de S. enterica de la vraie Lac_Co, reprise par construction")
log_msg(sprintf("       %-14s%s", "serie",
                paste(sprintf("%9s", paste0("D", tps_communs)), collapse = "")))
for (cible in CIBLE_REELLE) {
  rs <- reel_obs[[paste0(cible, "__salmonella")]]
  re <- reel_obs[[paste0(cible, "__ecoli")]]
  v <- vapply(tps_communs, function(t)
    sum(rs$Reads[rs$Time == t]) /
    (sum(rs$Reads[rs$Time == t]) + sum(re$Reads[re$Time == t])), numeric(1))
  log_msg(sprintf("       %-14s%s", cible,
                  paste(sprintf("%8.2f%%", 100 * v), collapse = "")))
}

k1 <- names(synth)[1]
esp1 <- sub("^.*__", "", k1)
src1 <- J$source[J$synthetique == sub("__.*$", "", k1) & J$espece == esp1][1]
mono1 <- .prep(paste0(src1, "__", esp1))
log_msg(sprintf("   (c) origine : %s — %.1f %% des lignees issues de %s",
                k1, 100 * mean(unique(synth[[k1]]$ID) %in% unique(mono1$ID)),
                src1))

log_msg("   (d) etalon interne a T0 — meme echantillon biologique")
log_msg(sprintf("       %-12s%14s%16s%14s%10s", "espece", "reel observe",
                "reel reech.", "synthetique", "ecart"))
etalon_ok <- TRUE
for (esp in c("salmonella", "ecoli")) {
  n_obs <- median(vapply(CIBLE_REELLE, function(c)
    .n_lign(reel_obs[[paste0(c, "__", esp)]], 0), numeric(1)))
  n_ree <- median(vapply(names(reel_reech)[grepl(paste0("__", esp, "$"),
                                                 names(reel_reech))],
                         function(k) .n_lign(reel_reech[[k]], 0), numeric(1)))
  n_syn <- median(vapply(names(synth)[grepl(paste0("__", esp, "$"),
                                            names(synth))],
                         function(k) .n_lign(synth[[k]], 0), numeric(1)))
  ecart <- abs(n_ree - n_syn) / n_ree
  if (ecart > 0.05) etalon_ok <- FALSE
  log_msg(sprintf("       %-12s%14s%16s%14s%9.1f%%", esp,
                  format(n_obs, big.mark = " "), format(n_ree, big.mark = " "),
                  format(n_syn, big.mark = " "), 100 * ecart))
}
log_msg("       ", if (etalon_ok) "OK — ecart sous 5 %, construction validee"
        else "ECHEC — ne pas interpreter la suite")

# --- aperçu ---
comp <- list()
for (cible in CIBLE_REELLE) for (esp in c("salmonella", "ecoli")) {
  for (t in tps_communs) {
    comp[[length(comp) + 1L]] <- data.frame(
      cible = cible, espece = esp, temps = t, type = "reel observe",
      n_lignees = .n_lign(reel_obs[[paste0(cible, "__", esp)]], t),
      stringsAsFactors = FALSE)
    for (k in .cles(reel_reech, "Reech", cible, esp))
      comp[[length(comp) + 1L]] <- data.frame(
        cible = cible, espece = esp, temps = t, type = "reel reechantillonne",
        n_lignees = .n_lign(reel_reech[[k]], t), stringsAsFactors = FALSE)
    for (k in .cles(synth, "Synth", cible, esp))
      comp[[length(comp) + 1L]] <- data.frame(
        cible = cible, espece = esp, temps = t, type = "synthetique",
        n_lignees = .n_lign(synth[[k]], t), stringsAsFactors = FALSE)
  }
}
C <- do.call(rbind, comp)
C$type <- factor(C$type, levels = c("reel observe", "reel reechantillonne",
                                    "synthetique"))

log_msg("")
log_msg("APERÇU — lignées détectées, procédure identique de part et d'autre")
log_msg("   La comparaison valide est REEL REECHANTILLONNE contre SYNTHETIQUE.")
log_msg(sprintf("   %-12s%-6s%14s%16s%14s%10s", "espece", "jour",
                "reel observe", "reel reech.", "synthetique", "rapport"))
for (esp in c("salmonella", "ecoli")) {
  for (t in tps_communs) {
    a <- median(C$n_lignees[C$espece == esp & C$temps == t &
                            C$type == "reel observe"])
    b <- median(C$n_lignees[C$espece == esp & C$temps == t &
                            C$type == "reel reechantillonne"])
    d <- median(C$n_lignees[C$espece == esp & C$temps == t &
                            C$type == "synthetique"])
    log_msg(sprintf("   %-12s%-6s%14s%16s%14s%10.2f", esp, t,
                    format(a, big.mark = " "), format(b, big.mark = " "),
                    format(d, big.mark = " "), d / max(b, 1)))
  }
  log_msg("")
}
log_msg("   rapport = synthetique / reel reechantillonne. Au-dessus de 1, le")
log_msg("   modele nul retient plus de lignees que la vraie coculture.")

theme_ici <- if (exists("theme_Publication")) theme_Publication else
  function(...) theme_bw()
p <- ggplot(C[C$type != "reel observe", ],
            aes(factor(temps), n_lignees, fill = type)) +
  geom_boxplot(outlier.size = 0.5, linewidth = 0.3) +
  geom_point(data = C[C$type == "reel observe", ],
             aes(factor(temps), n_lignees), colour = "black", size = 1.2,
             inherit.aes = FALSE) +
  facet_grid(espece ~ cible, scales = "free_y") +
  scale_fill_manual(values = c("reel reechantillonne" = "#D55E00",
                               "synthetique" = "#0072B2"), name = NULL) +
  scale_y_log10() +
  labs(x = "jour", y = "lignees detectees",
       title = "Contrôle de construction — richesse à procédure identique",
       subtitle = paste("Points noirs : reel observe (tire une seule fois).",
                        "Boites : les deux jeux tires deux fois.")) +
  theme_ici(base_size = 10)
suppressWarnings(ggsave(file.path(D_FIGURES, "synth_verification.pdf"), p,
                        width = 12, height = 7))

log_msg("sortie : ", file.path(D_INTERIM, "06_synthetique.rds"))

if (exists("log_end")) {
  ok <- tryCatch({ log_end(T_MODULE); TRUE }, error = function(e) FALSE)
  if (!ok) tryCatch(log_end(), error = function(e)
    log_msg("terminé en ",
            round(difftime(Sys.time(), T_MODULE, units = "secs")), " s"))
} else {
  log_msg("terminé en ",
          round(difftime(Sys.time(), T_MODULE, units = "secs")), " s")
}
