# Recalcule les résultats établis avant l'ancrage sur T0.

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

library(ggplot2)

if (!exists("IMPORT")) IMPORT <- readRDS(file.path(D_INTERIM, "01_import.rds"))
if (is.null(IMPORT$ancre))
  stop("IMPORT$ancre absent : lancer 1_intersection/1b_ancrage.R d'abord")

ANC  <- IMPORT$ancre
BRUT <- IMPORT$brut

log_start("3_diversity_6 — résultats corrigés sous ancrage")

.info <- function(cle) list(
  serie     = sub("__.*$", "", cle),
  condition = sub("_R[0-9]+$", "", sub("__.*$", "", cle)),
  espece    = sub("^.*__", "", cle))

calc_q1 <- function(p) { p <- p[p > 0]; exp(-sum(p * log(p))) }

# --- fréquence de la lignée dominante ---
log_msg("")
log_msg("1. FRÉQUENCE DE LA LIGNÉE DOMINANTE AU DERNIER POINT")

dom <- list()
for (jeu in c("brut", "ancre")) {
  L <- if (jeu == "brut") BRUT else ANC
  for (cle in names(L)) {
    d <- L[[cle]]; d <- d[d$Reads > 0, ]
    if (!nrow(d)) next
    tf <- max(d$Time)
    x <- d[d$Time == tf, ]
    if (!nrow(x)) next
    i <- .info(cle)
    dom[[length(dom) + 1L]] <- data.frame(
      jeu = jeu, serie = i$serie, condition = i$condition, espece = i$espece,
      temps = tf, f_dominante = max(x$Reads) / sum(x$Reads),
      n_lignees = nrow(x), stringsAsFactors = FALSE)
  }
}
DOM <- do.call(rbind, dom)
write.csv(DOM, file.path(D_TABLES, "corrige_dominante.csv"), row.names = FALSE)

for (esp in sort(unique(DOM$espece))) {
  log_msg(""); log_msg("   ", esp, " — mediane des replicats")
  log_msg(sprintf("   %-12s%16s%16s%12s", "condition", "avant ancrage",
                  "sous ancrage", "rapport"))
  for (cond in sort(unique(DOM$condition[DOM$espece == esp]))) {
    b <- median(DOM$f_dominante[DOM$espece == esp & DOM$condition == cond &
                                DOM$jeu == "brut"])
    a <- median(DOM$f_dominante[DOM$espece == esp & DOM$condition == cond &
                                DOM$jeu == "ancre"])
    log_msg(sprintf("   %-12s%15.1f%%%15.1f%%%12.1f", cond,
                    100 * b, 100 * a, a / b))
  }
}
log_msg("")
log_msg("   Le gradient annonce dans le memoire (0,8 / 8,1 / 25 / 35 %)")
log_msg("   est a remplacer par la colonne 'sous ancrage'.")

# --- hypothèse démographique ---
log_msg("")
log_msg("2. HYPOTHÈSE DÉMOGRAPHIQUE — la part de l'espèce détermine-t-elle q1 ?")

pts <- list()
series_base <- unique(vapply(names(ANC), function(k) .info(k)$serie,
                             character(1)))
for (s in series_base) {
  ks <- paste0(s, "__salmonella"); ke <- paste0(s, "__ecoli")
  ds <- ANC[[ks]]; de <- ANC[[ke]]
  if (is.null(ds) || is.null(de)) next
  ds <- ds[ds$Reads > 0, ]; de <- de[de$Reads > 0, ]
  for (t in sort(intersect(unique(ds$Time), unique(de$Time)))) {
    rs <- sum(ds$Reads[ds$Time == t]); re <- sum(de$Reads[de$Time == t])
    if (rs + re == 0) next
    x <- ds[ds$Time == t, ]
    pts[[length(pts) + 1L]] <- data.frame(
      serie = s, condition = sub("_R[0-9]+$", "", s), temps = t,
      part_sal = rs / (rs + re), reads_sal = rs,
      q1 = calc_q1(x$Reads / sum(x$Reads)), stringsAsFactors = FALSE)
  }
}
P <- do.call(rbind, pts)
P <- P[P$temps > 0, ]              # T0 est commun a tout le monde
write.csv(P, file.path(D_TABLES, "corrige_demographie.csv"), row.names = FALSE)

rho_global <- suppressWarnings(cor(P$part_sal, P$q1, method = "spearman"))
log_msg(sprintf("   correlation globale part vs q1 : rho = %+.3f  (n = %d)",
                rho_global, nrow(P)))
log_msg("   Attention : cette valeur confond l'effet du temps, les deux")
log_msg("   quantites decroissant ensemble. Elle ne prouve rien seule.")

log_msg("")
log_msg("   correlation À POINT TEMPOREL FIXÉ — c'est celle qui compte")
log_msg(sprintf("   %-8s%8s%14s%16s", "jour", "n", "rho", "lecture"))
rhos <- list()
for (t in sort(unique(P$temps))) {
  s <- P[P$temps == t, ]
  if (nrow(s) < 5) next
  r <- suppressWarnings(cor(s$part_sal, s$q1, method = "spearman"))
  log_msg(sprintf("   %-8s%8d%14.3f%16s", t, nrow(s), r,
                  if (abs(r) > 0.7) "forte" else
                  if (abs(r) > 0.4) "moderee" else "faible"))
  rhos[[length(rhos) + 1L]] <- data.frame(temps = t, n = nrow(s), rho = r)
}
R <- do.call(rbind, rhos)

log_msg("")
log_msg("   CONTRE-EXEMPLES — paires de points a part appariee (facteur 1,3)")
log_msg("   dont les q1 different le plus")
pa <- list()
for (i in seq_len(nrow(P) - 1)) for (j in (i + 1):nrow(P)) {
  if (P$condition[i] == P$condition[j]) next
  r <- P$part_sal[i] / P$part_sal[j]
  if (r < 1/1.3 || r > 1.3) next
  pa[[length(pa) + 1L]] <- data.frame(
    a = paste0(P$serie[i], " D", P$temps[i]),
    b = paste0(P$serie[j], " D", P$temps[j]),
    part_a = P$part_sal[i], part_b = P$part_sal[j],
    q1_a = P$q1[i], q1_b = P$q1[j],
    rapport_q1 = max(P$q1[i], P$q1[j]) / max(min(P$q1[i], P$q1[j]), 1e-9),
    stringsAsFactors = FALSE)
}
PA <- do.call(rbind, pa)
if (!is.null(PA)) {
  PA <- PA[order(-PA$rapport_q1), ]
  log_msg(sprintf("   %-22s%-22s%12s%12s%10s", "point A", "point B",
                  "part", "q1 A / q1 B", "rapport"))
  for (i in seq_len(min(8, nrow(PA))))
    log_msg(sprintf("   %-22s%-22s%11.2f%%%6.0f /%5.0f%10.1f", PA$a[i], PA$b[i],
                    100 * PA$part_a[i], PA$q1_a[i], PA$q1_b[i],
                    PA$rapport_q1[i]))
  log_msg("")
  log_msg(sprintf("   %d paires appariees | rapport median des q1 : %.1f | max : %.1f",
                  nrow(PA), median(PA$rapport_q1), max(PA$rapport_q1)))
} else log_msg("   aucune paire appariee trouvee")

log_msg("")
log_msg("   LECTURE. Une correlation forte a point fixe soutiendrait")
log_msg("   l'hypothese demographique. Une correlation faible, avec des")
log_msg("   paires a part identique et q1 tres differents, la refute.")

# --- recouvrement entre réplicats ---
log_msg("")
log_msg("3. RECOUVREMENT ENTRE RÉPLICATS — sur les séquences, sous ancrage")

jac <- function(a, b) length(intersect(a, b)) / length(union(a, b))

rec <- list()
for (jeu in c("brut", "ancre")) {
  L <- if (jeu == "brut") BRUT else ANC
  cles <- names(L)
  for (esp in c("salmonella", "ecoli")) {
    conds <- unique(vapply(grep(paste0("__", esp, "$"), cles, value = TRUE),
                           function(k) .info(k)$condition, character(1)))
    for (cond in conds) {
      ks <- grep(paste0("^", cond, "_R[0-9]+__", esp, "$"), cles, value = TRUE)
      if (length(ks) < 2) next
      ens <- lapply(ks, function(k) {
        d <- L[[k]]; d <- d[d$Reads > 0 & d$Time > 0, ]
        unique(d$Center) })
      cb <- utils::combn(length(ens), 2)
      v <- vapply(seq_len(ncol(cb)), function(i)
        jac(ens[[cb[1, i]]], ens[[cb[2, i]]]), numeric(1))
      rec[[length(rec) + 1L]] <- data.frame(
        jeu = jeu, espece = esp, condition = cond, n_paires = length(v),
        jaccard = median(v), jaccard_min = min(v), jaccard_max = max(v),
        n_median = median(vapply(ens, length, numeric(1))),
        stringsAsFactors = FALSE)
    }
  }
}
REC <- do.call(rbind, rec)
write.csv(REC, file.path(D_TABLES, "corrige_recouvrement.csv"),
          row.names = FALSE)

for (esp in sort(unique(REC$espece))) {
  log_msg(""); log_msg("   ", esp, " — hors T0, sur les sequences")
  log_msg(sprintf("   %-12s%16s%16s%16s", "condition", "avant ancrage",
                  "sous ancrage", "lignees (med.)"))
  for (cond in sort(unique(REC$condition[REC$espece == esp]))) {
    b <- REC$jaccard[REC$jeu == "brut" & REC$espece == esp &
                     REC$condition == cond]
    a <- REC$jaccard[REC$jeu == "ancre" & REC$espece == esp &
                     REC$condition == cond]
    n <- REC$n_median[REC$jeu == "ancre" & REC$espece == esp &
                      REC$condition == cond]
    if (!length(b) || !length(a)) next
    log_msg(sprintf("   %-12s%16.3f%16.3f%16s", cond, b, a,
                    format(round(n), big.mark = " ")))
  }
}
log_msg("")
log_msg("   Le registre porte 0,804 chez E. coli et 0,965 chez S. enterica.")
log_msg("   Un ecart important sous ancrage doit y etre corrige.")

# --- figure ---
theme_ici <- if (exists("theme_Publication")) theme_Publication else
  function(...) theme_bw()

p <- ggplot(P, aes(part_sal, q1, colour = condition)) +
  geom_point(aes(size = temps), alpha = 0.8) +
  scale_x_log10(labels = function(x) paste0(100 * x, " %")) +
  scale_y_log10() +
  scale_size_continuous(range = c(1, 4), name = "jour") +
  labs(x = "part de S. enterica dans la librairie (log)",
       y = "q1 de S. enterica (log)",
       title = "L'abondance determine-t-elle la diversite ?",
       subtitle = paste("Hypothese demographique : les points devraient",
                        "s'aligner. Des points a meme abscisse et q1",
                        "tres differents la refutent.")) +
  theme_ici(base_size = 10)
suppressWarnings(ggsave(file.path(D_FIGURES, "corrige_demographie.pdf"), p,
                        width = 9, height = 6.5))

log_msg(""); log_msg("figures : ", D_FIGURES)

if (exists("log_end")) {
  ok <- tryCatch({ log_end(T_MODULE); TRUE }, error = function(e) FALSE)
  if (!ok) tryCatch(log_end(), error = function(e)
    log_msg("terminé en ",
            round(difftime(Sys.time(), T_MODULE, units = "secs")), " s"))
} else {
  log_msg("terminé en ",
          round(difftime(Sys.time(), T_MODULE, units = "secs")), " s")
}
