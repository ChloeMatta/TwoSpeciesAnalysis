# Réel contre modèle nul : diversité et identité des gagnants.

T_MODULE <- Sys.time()
set.seed(20260814)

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

S <- readRDS(file.path(D_INTERIM, "06_synthetique.rds"))
tps <- S$tps

if (!exists("IMPORT")) IMPORT <- readRDS(file.path(D_INTERIM, "01_import.rds"))
CENTRES <- IMPORT$centres
if (is.null(CENTRES))
  stop("IMPORT$centres absent : impossible de comparer les series entre elles")

# --- paramètres ---
N_TOP    <- 100
N_PAIRES <- 60
ESPECES  <- c("salmonella", "ecoli")

# --- traduction des identifiants en séquences ---
log_start("6_synthetic_2 — réel contre modèle nul")

serie_origine <- function(cle) {
  esp  <- sub("^.*__", "", cle)
  base <- sub("__.*$", "", cle)
  if (grepl("^Reech_", base)) {
    r <- sub("^Reech_(R[0-9]+)_[0-9]+$", "\\1", base)
    paste0("Lac_Co_", r, "__", esp)
  } else if (grepl("^Synth_", base)) {
    if (esp == "salmonella")
      paste0("Ace_Mono_", sub("^Synth_R[0-9]+_S(R[0-9]+)_E.*$", "\\1", base),
             "__salmonella")
    else
      paste0("Met_Mono_", sub("^Synth_R[0-9]+_S.*_E(R[0-9]+)$", "\\1", base),
             "__ecoli")
  } else NA_character_
}

cles_toutes <- c(names(S$reel_reech), names(S$synth))
MAP <- lapply(cles_toutes, function(k) {
  o <- serie_origine(k)
  if (is.na(o) || is.null(CENTRES[[o]]))
    stop("serie d'origine introuvable pour ", k, " (cherche : ", o, ")")
  CENTRES[[o]]
})
names(MAP) <- cles_toutes
log_msg(length(MAP), " series tracees vers leur table ID -> Center")

freqs <- function(cle, t) {
  d <- if (!is.null(S$reel_reech[[cle]])) S$reel_reech[[cle]] else S$synth[[cle]]
  if (is.null(d)) return(NULL)
  x <- d[d$Time == t, ]
  if (!nrow(x)) return(NULL)
  ctr <- MAP[[cle]]$Center[match(x$ID, MAP[[cle]]$ID)]
  ok <- !is.na(ctr)
  if (!any(ok)) return(NULL)
  a <- tapply(x$Reads[ok], ctr[ok], sum)
  v <- as.numeric(a) / sum(a)
  names(v) <- names(a)
  v
}

# --- métriques ---
jaccard_top <- function(a, b, n = N_TOP) {
  ta <- names(sort(a, decreasing = TRUE))[seq_len(min(n, length(a)))]
  tb <- names(sort(b, decreasing = TRUE))[seq_len(min(n, length(b)))]
  length(intersect(ta, tb)) / length(union(ta, tb))
}
spearman_communes <- function(a, b) {
  ids <- intersect(names(a), names(b))
  if (length(ids) < 10) return(NA_real_)
  suppressWarnings(stats::cor(a[ids], b[ids], method = "spearman"))
}
meme_dominante <- function(a, b) names(which.max(a)) == names(which.max(b))

comparer <- function(cles_a, cles_b, t, meme_liste = FALSE) {
  paires <- if (meme_liste) {
    if (length(cles_a) < 2) return(NULL)
    m <- t(utils::combn(length(cles_a), 2))
    cbind(cles_a[m[, 1]], cles_a[m[, 2]])
  } else as.matrix(expand.grid(cles_a, cles_b, stringsAsFactors = FALSE))
  if (nrow(paires) > N_PAIRES)
    paires <- paires[sample(nrow(paires), N_PAIRES), , drop = FALSE]
  out <- lapply(seq_len(nrow(paires)), function(i) {
    fa <- freqs(paires[i, 1], t); fb <- freqs(paires[i, 2], t)
    if (is.null(fa) || is.null(fb)) return(NULL)
    data.frame(jaccard = jaccard_top(fa, fb),
               spearman = spearman_communes(fa, fb),
               dominante = meme_dominante(fa, fb), stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

cibles <- unique(sub("^Reech_", "", sub("_[0-9]+__.*$", "",
                                        names(S$reel_reech))))
res <- list()

for (esp in ESPECES) {

  suff <- paste0("__", esp, "$")
  k_reech <- grep(suff, names(S$reel_reech), value = TRUE)
  k_synth <- grep(suff, names(S$synth), value = TRUE)

  for (t in tps) {

    a <- do.call(rbind, lapply(cibles, function(cb)
      comparer(grep(paste0("^Reech_", cb, "_"), k_reech, value = TRUE),
               NULL, t, meme_liste = TRUE)))

    b <- NULL
    if (length(cibles) > 1) {
      pb <- t(utils::combn(length(cibles), 2))
      b <- do.call(rbind, lapply(seq_len(nrow(pb)), function(i)
        comparer(grep(paste0("^Reech_", cibles[pb[i, 1]], "_"), k_reech, value = TRUE),
                 grep(paste0("^Reech_", cibles[pb[i, 2]], "_"), k_reech, value = TRUE),
                 t)))
    }

    cc <- do.call(rbind, lapply(cibles, function(cb)
      comparer(grep(paste0("^Reech_", cb, "_"), k_reech, value = TRUE),
               grep(paste0("^Synth_", cb, "_"), k_synth, value = TRUE), t)))

    dd <- do.call(rbind, lapply(cibles, function(cb)
      comparer(grep(paste0("^Synth_", cb, "_"), k_synth, value = TRUE),
               NULL, t, meme_liste = TRUE)))

    for (nm in c("A", "B", "C", "D")) {
      x <- list(A = a, B = b, C = cc, D = dd)[[nm]]
      if (is.null(x) || !nrow(x)) next
      res[[length(res) + 1L]] <- data.frame(
        espece = esp, temps = t, categorie = nm, n_paires = nrow(x),
        jaccard = median(x$jaccard, na.rm = TRUE),
        jaccard_bas = as.numeric(quantile(x$jaccard, 0.1, na.rm = TRUE)),
        jaccard_haut = as.numeric(quantile(x$jaccard, 0.9, na.rm = TRUE)),
        spearman = median(x$spearman, na.rm = TRUE),
        pct_meme_dominante = 100 * mean(x$dominante, na.rm = TRUE),
        stringsAsFactors = FALSE)
    }
  }
}

ID <- do.call(rbind, res)
ID$libelle <- c(A = "A repliques du meme", B = "B replicats reels",
                C = "C reel vs synthetique",
                D = "D synthetiques entre eux")[ID$categorie]
write.csv(ID, file.path(D_TABLES, "synth_identite.csv"), row.names = FALSE)

# --- vérification de la correction ---
log_msg("")
log_msg("VÉRIFICATION — à T0, les trois réplicats sont le même échantillon")
log_msg("   B doit donc rejoindre A. Si ce n'est pas le cas, la traduction")
log_msg("   en séquences n'a pas fonctionné et rien n'est utilisable.")
ok_trad <- TRUE
for (esp in ESPECES) {
  ja <- ID$jaccard[ID$espece == esp & ID$temps == 0 & ID$categorie == "A"]
  jb <- ID$jaccard[ID$espece == esp & ID$temps == 0 & ID$categorie == "B"]
  if (!length(ja) || !length(jb)) next
  bon <- jb > 0.7 * ja
  if (!bon) ok_trad <- FALSE
  log_msg(sprintf("   %-12s A = %.3f | B = %.3f   %s", esp, ja, jb,
                  if (bon) "OK" else "ECHEC"))
}
if (!ok_trad) log_msg("   >>> NE PAS INTERPRETER LA SUITE <<<")

# --- lecture ---
for (esp in ESPECES) {
  log_msg(""); log_msg("IDENTITÉ DES GAGNANTS — ", esp)
  log_msg(sprintf("   %-6s%-26s%10s%12s%16s", "jour", "comparaison",
                  "Jaccard", "Spearman", "meme dominante"))
  for (t in tps) {
    for (nm in c("A", "B", "C", "D")) {
      x <- ID[ID$espece == esp & ID$temps == t & ID$categorie == nm, ]
      if (!nrow(x)) next
      log_msg(sprintf("   %-6s%-26s%10.3f%12s%15.0f%%", t, x$libelle, x$jaccard,
                      if (is.na(x$spearman)) "—" else sprintf("%.3f", x$spearman),
                      x$pct_meme_dominante))
    }
    log_msg("")
  }
}

log_msg("CONCLUSION SUR L'IDENTITÉ")
for (esp in ESPECES) {
  tf <- max(tps)
  g <- function(nm) ID$jaccard[ID$espece == esp & ID$temps == tf &
                               ID$categorie == nm]
  ja <- g("A"); jb <- g("B"); jc <- g("C")
  if (!length(jb) || !length(jc)) next
  log_msg(sprintf("   %-12s D%s : plafond %.3f | replicats reels %.3f | reel vs nul %.3f",
                  esp, tf, ja, jb, jc))
  log_msg("      ", if (jc < 0.5 * jb)
            "le modele nul retient d'AUTRES lignees — le partenaire change qui gagne"
          else if (jc < 0.8 * jb)
            "recouvrement reduit — effet sur l'identite, mais partiel"
          else
            "memes gagnants — l'effet porte sur le nombre, pas sur l'identite")
}

# --- diversité ---
calc_q0 <- function(p) sum(p > 0)
calc_q1 <- function(p) { p <- p[p > 0]; exp(-sum(p * log(p))) }
calc_qi <- function(p) { p <- p[p > 0]; if (!length(p)) NA else 1 / max(p) }

div <- list()
for (esp in ESPECES) for (t in tps)
  for (grp in c("reel", "synthetique")) {
    cles <- grep(paste0("__", esp, "$"),
                 names(if (grp == "reel") S$reel_reech else S$synth), value = TRUE)
    for (k in cles) {
      f <- freqs(k, t); if (is.null(f)) next
      div[[length(div) + 1L]] <- data.frame(
        espece = esp, temps = t, groupe = grp, serie = k,
        q0 = calc_q0(f), q1 = calc_q1(f), qinf = calc_qi(f),
        stringsAsFactors = FALSE)
    }
  }
DV <- do.call(rbind, div)
write.csv(DV, file.path(D_TABLES, "synth_diversite.csv"), row.names = FALSE)

for (esp in ESPECES) {
  log_msg(""); log_msg("DIVERSITÉ — ", esp,
                       " (médianes ; profondeur appariée par construction)")
  log_msg(sprintf("   %-6s%12s%14s%12s%14s%12s%14s", "jour", "q1 reel",
                  "q1 nul", "q-inf reel", "q-inf nul", "q0 reel", "q0 nul"))
  for (t in tps) {
    r <- DV[DV$espece == esp & DV$temps == t & DV$groupe == "reel", ]
    s <- DV[DV$espece == esp & DV$temps == t & DV$groupe == "synthetique", ]
    if (!nrow(r) || !nrow(s)) next
    log_msg(sprintf("   %-6s%12.1f%14.1f%12.1f%14.1f%12s%14s", t,
                    median(r$q1), median(s$q1), median(r$qinf), median(s$qinf),
                    format(round(median(r$q0)), big.mark = " "),
                    format(round(median(s$q0)), big.mark = " ")))
  }
}

# --- figures ---
theme_ici <- if (exists("theme_Publication")) theme_Publication else
  function(...) theme_bw()

p1 <- ggplot(ID, aes(temps, jaccard, colour = libelle, group = libelle)) +
  geom_ribbon(aes(ymin = jaccard_bas, ymax = jaccard_haut, fill = libelle),
              alpha = 0.12, colour = NA) +
  geom_line(linewidth = 0.9) + geom_point(size = 1.8) +
  facet_wrap(~ espece) + scale_x_continuous(breaks = tps) +
  labs(x = "jour", y = paste("Jaccard sur les", N_TOP, "sequences dominantes"),
       colour = NULL, fill = NULL,
       title = "Le partenaire change-t-il l'identite des gagnants ?",
       subtitle = paste("Comparaison sur les SEQUENCES.",
                        "A est le plafond atteignable ;",
                        "si C decroche de B, la coculture selectionne autrement.")) +
  theme_ici(base_size = 10)
suppressWarnings(ggsave(file.path(D_FIGURES, "synth_identite.pdf"), p1,
                        width = 11, height = 6))

DL <- reshape(DV[, c("espece","temps","groupe","serie","q1","qinf")],
              direction = "long", varying = c("q1","qinf"), v.names = "valeur",
              timevar = "indice", times = c("q1","q-inf"),
              idvar = c("serie","temps"))
p2 <- ggplot(DL, aes(factor(temps), valeur, fill = groupe)) +
  geom_boxplot(outlier.size = 0.4, linewidth = 0.3) +
  facet_grid(indice ~ espece, scales = "free_y") + scale_y_log10() +
  scale_fill_manual(values = c(reel = "#D55E00", synthetique = "#0072B2"),
                    name = NULL) +
  labs(x = "jour", y = "valeur (echelle log)",
       title = "Diversite : coculture reelle contre modele nul",
       subtitle = "Profondeur et procedure de tirage identiques de part et d'autre.") +
  theme_ici(base_size = 10)
suppressWarnings(ggsave(file.path(D_FIGURES, "synth_diversite.pdf"), p2,
                        width = 11, height = 7))

log_msg(""); log_msg("figures : ", D_FIGURES)
log_msg("")
log_msg("   À REMONTER DANS 1_importReshape.R : ajouter Center a IMPORT$brut.")
log_msg("   Sans quoi le piege des identifiants par serie se representera.")

if (exists("log_end")) {
  ok <- tryCatch({ log_end(T_MODULE); TRUE }, error = function(e) FALSE)
  if (!ok) tryCatch(log_end(), error = function(e)
    log_msg("terminé en ",
            round(difftime(Sys.time(), T_MODULE, units = "secs")), " s"))
} else {
  log_msg("terminé en ",
          round(difftime(Sys.time(), T_MODULE, units = "secs")), " s")
}
