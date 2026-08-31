# Rassemble les chiffres destinés à la rédaction : valeur, source et réserve.

T_MODULE <- Sys.time()

if (!exists("log_msg"))   log_msg   <- function(...) cat(..., "\n", sep = "")
if (!exists("log_start")) log_start <- function(x) log_msg("\n=== ", x, " ===")

.dir <- function(nom, defaut) {
  if (exists(nom)) get(nom) else {
    dir.create(defaut, recursive = TRUE, showWarnings = FALSE); defaut
  }
}
D_TABLES <- .dir("DIR_TABLES", file.path("results", "tables"))

log_start("7_report_1 — chiffres du mémoire")

manquants <- character(0)
lire <- function(nom) {
  f <- file.path(D_TABLES, nom)
  if (!file.exists(f)) { manquants <<- c(manquants, nom); return(NULL) }
  read.csv(f, stringsAsFactors = FALSE)
}

L <- list()
add <- function(rubrique, quantite, valeur, source, reserve = "") {
  L[[length(L) + 1L]] <<- data.frame(
    rubrique = rubrique, quantite = quantite,
    valeur = as.character(valeur), source = source, reserve = reserve,
    stringsAsFactors = FALSE)
}
fmt <- function(x, d = 1) formatC(x, format = "f", digits = d, big.mark = " ")

# --- diversité ---
G <- lire("diversite_T0_gradient.csv")
if (!is.null(G)) {
  for (i in seq_len(nrow(G))) {
    add("Diversite", paste0("q1 — ", G$espece[i], " / ", G$condition[i]),
        fmt(G$q1[i], 0), "3_diversity/5 (diversite_T0_gradient.csv)",
        "sous ancrage T0 ; dernier point de chaque serie ; mediane des replicats")
    add("Diversite", paste0("q-inf — ", G$espece[i], " / ", G$condition[i]),
        fmt(G$qinf[i], 1), "3_diversity/5 (diversite_T0_gradient.csv)",
        "sous ancrage T0 ; son inverse doit egaler la frequence de la dominante")
    add("Diversite", paste0("q0 rarefie — ", G$espece[i], " / ", G$condition[i]),
        fmt(G$q0_rarefie[i], 0), "3_diversity/5 (diversite_T0_gradient.csv)",
        "NON COMPARABLE ENTRE CONDITIONS : cible de rarefaction propre a chaque serie")
  }
  add("Diversite", "validation par convergence de deux criteres",
      "accord a 7 % entre persistance 5 points et ancrage T0",
      "3_diversity/5 (diversite_T0_convergence.csv)",
      "criteres sans ingredient commun ; argument central de QC-19")
  add("Diversite", "note de calendrier",
      "Ace_Mono s'arrete a D9, les autres a D10",
      "0_config (QC_EXCLUSIONS)",
      "les trois points Ace_Mono D10 sont exclus au controle qualite")
}

# --- abondance ---
P <- lire("doblin_part_especes.csv")
if (!is.null(P)) {
  P <- P[P$espece == "salmonella", ]
  P$condition <- sub("_R[0-9]+$", "", P$serie)
  for (cond in sort(unique(P$condition))) {
    s <- P[P$condition == cond, ]
    v <- s$part_ancre[s$temps == max(s$temps)]
    add("Abondance", paste0("part de S. enterica au dernier point — ", cond),
        paste0(fmt(100 * median(v), 2), " % (", fmt(100 * min(v), 2), " - ",
               fmt(100 * max(v), 2), ")"),
        "4_doblin/4 (doblin_part_especes.csv)",
        "jeu ancre ; les lectures brutes surestiment jusqu'a x8 aux points touches")
  }
  add("Abondance", "part de S. enterica a T0",
      paste0(fmt(100 * median(P$part_ancre[P$temps == 0]), 2), " %"),
      "4_doblin/4", "inoculum commun aux 24 series")
}

D <- lire("corrige_dominante.csv")
if (!is.null(D)) {
  D <- D[D$jeu == "ancre", ]
  for (esp in sort(unique(D$espece)))
    for (cond in sort(unique(D$condition[D$espece == esp]))) {
      v <- D$f_dominante[D$espece == esp & D$condition == cond]
      add("Abondance", paste0("frequence de la dominante — ", esp, " / ", cond),
          paste0(fmt(100 * median(v), 1), " %"),
          "3_diversity/6 (corrige_dominante.csv)",
          "REMPLACE la valeur du memoire ; l'ancien gradient 0,8/8,1/25/35 est faux")
    }
}

# --- contrôles qualité ---
A <- lire("ancrage_bilan.csv")
if (!is.null(A)) {
  for (esp in sort(unique(A$espece))) {
    prec <- A[A$espece == esp & A$temps %in% c(1, 2, 3), ]
    tard <- A[A$espece == esp & A$temps >= 6, ]
    add("Controle qualite",
        paste0("lectures conservees par l'ancrage, D1-D3 — ", esp),
        paste0(fmt(median(prec$pct_lectures_gardees), 1), " %"),
        "1_intersection/1b (ancrage_bilan.csv)",
        "proche de 100 : l'ancrage ne coupe rien avant D6")
    add("Controle qualite",
        paste0("lectures conservees par l'ancrage, D6-D10 — ", esp),
        paste0(fmt(median(tard$pct_lectures_gardees), 1), " %"),
        "1_intersection/1b (ancrage_bilan.csv)",
        "l'ecart avec D1-D3 mesure l'ampleur de QC-18")
  }
}

# --- Doblin ---
CO <- lire("doblin_coherence.csv")
if (!is.null(CO)) {
  S <- CO[CO$est_seuil_retenu %in% c(TRUE, "TRUE"), ]
  S <- S[!duplicated(S$serie), ]
  reel <- S[!grepl("^Synth_|^Reech_", S$serie), ]

  for (esp in sort(unique(reel$espece)))
    for (cond in sort(unique(reel$condition[reel$espece == esp]))) {
      s <- reel[reel$espece == esp & reel$condition == cond, ]
      if (!nrow(s)) next

      ec <- median(s$r_median) - median(s$r_alea)
      note <- if (ec < 0.05)
        "AUCUNE DIFFERENCIATION : deux lignees au hasard sont aussi correlees que deux membres d'un meme cluster"
      else if (ec < 0.20) "differenciation faible"
      else "DIFFERENCIATION FORTE : les clusters separent des comportements reellement distincts"

      add("Doblin", paste0("correlation au hasard — ", esp, " / ", cond),
          paste0(fmt(min(s$r_alea), 2), " - ", fmt(max(s$r_alea), 2)),
          "4_doblin/3 (doblin_coherence.csv)", note)
      add("Doblin", paste0("coherence interne — ", esp, " / ", cond),
          paste0(fmt(min(s$r_median), 2), " - ", fmt(max(s$r_median), 2)),
          "4_doblin/3 (doblin_coherence.csv)",
          paste0("ecart au hasard : ", fmt(ec, 2)))
    }

  syn <- S[grepl("^Synth_", S$serie), ]; ree <- S[grepl("^Reech_", S$serie), ]
  if (nrow(syn) && nrow(ree))
    for (esp in sort(unique(syn$espece))) {
      a <- ree$r_median[ree$espece == esp]; b <- syn$r_median[syn$espece == esp]
      if (!length(a) || !length(b)) next
      add("Communaute synthetique",
          paste0("coherence des comportements — ", esp,
                 " : reel reechantillonne / modele nul"),
          paste0(fmt(min(a), 2), "-", fmt(max(a), 2), " / ",
                 fmt(min(b), 2), "-", fmt(max(b), 2)),
          "4_doblin/3 (doblin_coherence.csv)",
          "une coherence proche de 1 chez le nul signale une trajectoire unique decoupee arbitrairement")
    }
}

# --- DCM ---
ED <- lire("dcm_eigen_dominante.csv")
B  <- lire("dcm_bootstrap.csv")

if (!is.null(ED)) {
  ED$base <- sub("__.*$", "", ED$serie)
  fin <- do.call(rbind, lapply(split(ED, ED$serie), function(x)
    x[which.max(x$jour_fin), ]))
  reel <- fin[!grepl("^Synth_|^Reech_", fin$serie), ]

  for (esp in sort(unique(reel$espece)))
    for (cond in sort(unique(reel$condition[reel$espece == esp]))) {
      s <- reel[reel$espece == esp & reel$condition == cond, ]
      avec_ic <- !is.null(B) && any(B$espece == esp & B$condition == cond)
      res <- if (avec_ic) {
        bb <- B[B$espece == esp & B$condition == cond, ]
        paste0("IC95 par replicat ; ",
               if (all(bb$Re_bas > 0)) "divergence etablie"
               else if (all(bb$Re_haut < 0)) "retour a l'equilibre etabli"
               else "au moins un replicat indiscernable de zero")
      } else "SANS INTERVALLE : bootstrap non lance sur cette espece"
      add("DCM", paste0("Re(lambda_1) — ", esp, " / ", cond),
          paste(sprintf("%+.4f", s$Re), collapse = " ; "),
          "5_DCM/1 (dcm_eigen_dominante.csv)", res)
    }

  syn <- fin[grepl("^Synth_", fin$serie), ]; ree <- fin[grepl("^Reech_", fin$serie), ]
  if (nrow(syn) && nrow(ree))
    for (esp in sort(unique(syn$espece))) {
      a <- ree$Re[ree$espece == esp]; b <- syn$Re[syn$espece == esp]
      if (!length(a) || !length(b)) next
      add("Communaute synthetique",
          paste0("Re(lambda_1) — ", esp,
                 " : reel reechantillonne / modele nul"),
          paste0(paste(sprintf("%+.3f", a), collapse = " "), " / ",
                 paste(sprintf("%+.3f", b), collapse = " ")),
          "5_DCM/1 (dcm_eigen_dominante.csv)",
          "series a 6 points (pas de D10) : comparer entre elles, jamais au reel a 7 points")
    }
}

E <- lire("dcm_bilan.csv")
if (!is.null(E)) {
  E2 <- E[!is.na(E$n_clusters), ]
  add("DCM", "contrainte de rang",
      "rang <= 6 ; cond(J) passe de ~1e6 a 6 clusters a ~1e17 a 7",
      "5_DCM/2 (dcm_sensibilite.csv)",
      "21 des 24 decoupes rejetees sont singulieres, toutes a 7 clusters ou plus")
  add("DCM", "degres de liberte effectifs des LOESS (enp)",
      fmt(median(E2$enp, na.rm = TRUE), 1), "5_DCM/1 (dcm_bilan.csv)",
      "sur 7 points : la LOESS interpole plus qu'elle ne lisse (span 0,2)")
  add("DCM", "part de la derivee non soutenue par une observation",
      paste0(fmt(median(E2$pct_non_soutenu, na.rm = TRUE), 0), " %"),
      "5_DCM/1 (dcm_bilan.csv)",
      "trou D3-D6 : la DATE de bascule du signe n'est pas resoluble")
}

# --- communauté synthétique ---
SI <- lire("synth_identite.csv")
if (!is.null(SI))
  for (esp in sort(unique(SI$espece)))
    for (t in sort(unique(SI$temps))) {
      s <- SI[SI$espece == esp & SI$temps == t, ]
      b <- s$jaccard[s$categorie == "B"]; cc <- s$jaccard[s$categorie == "C"]
      db <- s$pct_meme_dominante[s$categorie == "B"]
      dc <- s$pct_meme_dominante[s$categorie == "C"]
      if (!length(b) || !length(cc)) next
      add("Communaute synthetique",
          paste0("Jaccard D", t, " — ", esp, " : replicats reels / reel vs nul"),
          paste0(fmt(b, 3), " / ", fmt(cc, 3)),
          "6_synthetic/2 (synth_identite.csv)",
          paste0("dominante commune : ", fmt(db, 0), " % / ", fmt(dc, 0), " %",
                 if (length(dc) && dc == 0 && length(db) && db > 50)
                   "  <-- le vainqueur differe" else ""))
    }

SD <- lire("synth_diversite.csv")
if (!is.null(SD))
  for (esp in sort(unique(SD$espece)))
    for (t in sort(unique(SD$temps))) {
      r <- SD$q1[SD$espece == esp & SD$temps == t & SD$groupe == "reel"]
      n <- SD$q1[SD$espece == esp & SD$temps == t & SD$groupe == "synthetique"]
      if (!length(r) || !length(n)) next
      rap <- median(r) / max(median(n), 1e-9)
      add("Communaute synthetique",
          paste0("q1 D", t, " — ", esp, " : reel / modele nul"),
          paste0(fmt(median(r), 1), " / ", fmt(median(n), 1)),
          "6_synthetic/2 (synth_diversite.csv)",
          paste0("rapport ", fmt(rap, 1), " ; profondeur et procedure de tirage identiques"))
    }

# --- réserves générales ---
add("Reserve", "objets absents de T0 (QC-18)",
    "jusqu'a 98 % des lectures S. enterica a D9 dans Lac_Co",
    "0_qc/8 + registre QC-18", "MECANISME NON TRANCHE — part en discussion")
add("Reserve", "modele nul en z-score", "non fait",
    "—", "tous les chiffres « N fois le hasard » du registre restent provisoires")
add("Reserve", "goulot demographique de S. enterica",
    "le modele nul apparie la profondeur de sequencage, pas la taille de population",
    "6_synthetic/1",
    "les ecarts de S. enterica a D1-D3 mesurent probablement ce goulot, pas une interaction")
add("Reserve", "ratios d'especes a D6, D9, D10",
    "non valides selon la question ouverte 3.1 du registre", "registre 12 aout",
    "l'ancrage traite QC-18, pas les excursions inter-especes")
add("Reserve", "ensemble ENSEMBLES_RANG (max_post)",
    "sans critere de persistance",
    "1_intersection/2_calculateIntersection.R",
    "seuil_post, l'ensemble principal, exige 4 points et est protege ; verifier tout chiffre issu du rang")

# --- écriture ---
R <- do.call(rbind, L)
write.csv(R, file.path(D_TABLES, "chiffres_memoire.csv"), row.names = FALSE)
if (length(manquants))
  write.csv(data.frame(fichier = manquants),
            file.path(D_TABLES, "chiffres_memoire_manquants.csv"),
            row.names = FALSE)

for (rub in unique(R$rubrique)) {
  s <- R[R$rubrique == rub, ]
  log_msg(""); log_msg("### ", toupper(rub), "  (", nrow(s), " entrees)")
  for (i in seq_len(nrow(s))) {
    log_msg(sprintf("   %-56s %s", s$quantite[i], s$valeur[i]))
    if (nzchar(s$reserve[i])) log_msg(sprintf("   %-56s -> %s", "", s$reserve[i]))
  }
}

log_msg("")
log_msg(nrow(R), " chiffres traces | ", length(unique(R$source)), " sources")
if (length(manquants)) {
  log_msg(""); log_msg("FICHIERS ABSENTS — rubriques incompletes")
  for (m in manquants) log_msg("   ", m)
}
log_msg("")
log_msg("   Un chiffre sans source ne doit pas entrer dans le texte.")

if (exists("log_end")) {
  ok <- tryCatch({ log_end(T_MODULE); TRUE }, error = function(e) FALSE)
  if (!ok) tryCatch(log_end(), error = function(e)
    log_msg("terminé en ",
            round(difftime(Sys.time(), T_MODULE, units = "secs")), " s"))
} else {
  log_msg("terminé en ",
          round(difftime(Sys.time(), T_MODULE, units = "secs")), " s")
}
