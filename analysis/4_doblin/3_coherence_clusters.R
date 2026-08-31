# Les clusters sont-ils cohérents, et où faut-il couper ?

T_MODULE <- Sys.time()
set.seed(1234)                      # sous-echantillonnage reproductible

if (!exists("log_msg"))   log_msg   <- function(...) cat(..., "\n", sep = "")
if (!exists("log_start")) log_start <- function(x) log_msg("\n=== ", x, " ===")

.dir <- function(nom, defaut) {
  if (exists(nom)) get(nom) else {
    dir.create(defaut, recursive = TRUE, showWarnings = FALSE); defaut
  }
}
D_TABLES  <- .dir("DIR_TABLES",  file.path("results", "tables"))
D_FIGURES <- .dir("DIR_FIGURES", file.path("results", "figures"))
D_DOBLIN  <- file.path(dirname(D_TABLES), "doblin")
D_CLUST   <- file.path(D_DOBLIN, "clusters")
dir.create(D_CLUST, recursive = TRUE, showWarnings = FALSE)

library(ggplot2)

# --- paramètres ---
HAUTEURS    <- seq(0.10, 0.90, by = 0.05)   # gamme de decoupes testees
MIN_MEMBRES <- 8                            # valeur de référence
MAX_MEMBRES <- 300      # plafond de sous-echantillonnage pour la mediane
N_ALEA      <- 20000    # paires tirees au hasard pour la reference

SERIES_TRACEES <- c("Ace_Co_R1__ecoli", "Lac_Co_R1__ecoli",
                    "Met_Co_R1__salmonella", "Ace_Mono_R1__salmonella")

# --- fonctions ---
coherence <- function(R, cl) {
  ks <- sort(unique(cl))
  res <- lapply(ks, function(k) {
    idx <- which(cl == k)
    n_vrai <- length(idx)
    if (n_vrai < MIN_MEMBRES) return(NULL)
    if (n_vrai > MAX_MEMBRES) idx <- sample(idx, MAX_MEMBRES)
    sub <- R[idx, idx]
    v <- sub[lower.tri(sub)]
    v <- v[is.finite(v)]
    if (length(v) < 3) return(NULL)
    data.frame(cluster = k, n = n_vrai, r_median = median(v),
               r_q10 = as.numeric(quantile(v, 0.10)),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, res)
}

# --- exécution ---
log_start("4_doblin_3 — cohérence des clusters")

f_seuils <- file.path(D_TABLES, "doblin_seuils_proposes.csv")
SEU <- read.csv(f_seuils, stringsAsFactors = FALSE)
SEU$espece <- sub("^.*__", "", SEU$serie)
commun <- tapply(SEU$seuil_auto, SEU$espece, median)

res <- list(); trace <- list()

for (i in seq_len(nrow(SEU))) {

  cle <- SEU$serie[i]
  f_rds <- file.path(D_DOBLIN, paste0(cle, "_hclust.rds"))
  f_csv <- file.path(D_DOBLIN, paste0(cle, "_filtered.csv"))
  if (!file.exists(f_rds) || !file.exists(f_csv)) next

  obj <- readRDS(f_rds)
  x <- read.csv(f_csv, check.names = FALSE, stringsAsFactors = FALSE)
  meta <- c("ID", "mean", "max", "points", "reads_total", "points_hors_t0")
  freq <- as.matrix(x[, !(names(x) %in% meta), drop = FALSE])
  temps <- as.numeric(colnames(freq))

  d <- freq; d[d == 0] <- NA
  R <- suppressWarnings(stats::cor(t(log10(d)), use = "pairwise.complete.obs"))

  n <- nrow(R)
  ii <- sample.int(n, min(N_ALEA, n * 5), replace = TRUE)
  jj <- sample.int(n, length(ii), replace = TRUE)
  ok <- ii != jj
  r_alea <- median(R[cbind(ii[ok], jj[ok])], na.rm = TRUE)

  log_msg(""); log_msg("   ", cle, sprintf("  (%d lignees | r aleatoire %.2f)",
                                           n, r_alea))

  sc <- round(as.numeric(commun[SEU$espece[i]]), 2)

  for (h in HAUTEURS) {
    cl <- cutree(obj$clust, h = h)
    co <- coherence(R, cl)
    if (is.null(co)) next
    res[[length(res) + 1L]] <- data.frame(
      serie = cle, espece = SEU$espece[i],
      condition = sub("_R[0-9]+$", "", sub("__.*$", "", cle)),
      hauteur = h, n_clusters = nrow(co),
      n_lignees = sum(co$n),
      r_median = weighted.mean(co$r_median, co$n),
      r_pire = min(co$r_median),
      r_alea = r_alea,
      est_seuil_retenu = isTRUE(abs(h - sc) < 1e-9),
      stringsAsFactors = FALSE)
  }

  cl <- cutree(obj$clust, h = sc)
  co <- coherence(R, cl)
  if (!is.null(co)) {
    log_msg(sprintf("      au seuil commun %.2f : %d clusters | r median %.2f | pire cluster %.2f",
                    sc, nrow(co), weighted.mean(co$r_median, co$n),
                    min(co$r_median)))
    res[[length(res) + 1L]] <- data.frame(
      serie = cle, espece = SEU$espece[i],
      condition = sub("_R[0-9]+$", "", sub("__.*$", "", cle)),
      hauteur = sc, n_clusters = nrow(co), n_lignees = sum(co$n),
      r_median = weighted.mean(co$r_median, co$n),
      r_pire = min(co$r_median), r_alea = r_alea,
      est_seuil_retenu = TRUE, stringsAsFactors = FALSE)
  }

  if (cle %in% SERIES_TRACEES) {
    cl <- cutree(obj$clust, h = sc)
    taille <- table(cl)
    gardes <- as.integer(names(taille)[taille >= MIN_MEMBRES])
    sel <- which(cl %in% gardes)
    if (length(sel)) {
      L <- log10(freq[sel, , drop = FALSE] + 1e-7)
      L <- L - rowMeans(L)                    # centrage par lignee
      trace[[cle]] <- data.frame(
        ID = rep(x$ID[sel], times = ncol(L)),
        Time = rep(temps, each = nrow(L)),
        valeur = as.numeric(L),
        cluster = rep(cl[sel], times = ncol(L)),
        stringsAsFactors = FALSE)
    }
  }

  rm(R, d); gc(verbose = FALSE)
}

CO <- do.call(rbind, res)
CO <- CO[order(CO$serie, CO$hauteur), ]
write.csv(CO, file.path(D_TABLES, "doblin_coherence.csv"), row.names = FALSE)

# --- lecture ---
log_msg("")
log_msg("COHÉRENCE AU SEUIL RETENU")
log_msg(sprintf("   %-26s%10s%12s%12s%12s", "serie", "clusters",
                "r median", "pire", "r aleatoire"))
S <- CO[CO$est_seuil_retenu, ]
S <- S[!duplicated(S$serie), ]
for (i in seq_len(nrow(S)))
  log_msg(sprintf("   %-26s%10d%12.2f%12.2f%12.2f", S$serie[i],
                  S$n_clusters[i], S$r_median[i], S$r_pire[i], S$r_alea[i]))

log_msg("")
log_msg("OÙ LA COHÉRENCE ATTEINT 0,80 — et ce que ça coûte en clusters")
log_msg(sprintf("   %-26s%10s%12s%14s", "serie", "hauteur", "clusters",
                "lignees"))
for (cle in unique(CO$serie)) {
  s <- CO[CO$serie == cle & !CO$est_seuil_retenu, ]
  s <- s[order(-s$hauteur), ]
  j <- which(s$r_median >= 0.80)
  if (!length(j)) { log_msg(sprintf("   %-26s%10s", cle, "jamais")); next }
  k <- j[1]
  log_msg(sprintf("   %-26s%10.2f%12d%14s", cle, s$hauteur[k],
                  s$n_clusters[k], format(s$n_lignees[k], big.mark = " ")))
}

# --- figures ---
theme_ici <- if (exists("theme_Publication")) theme_Publication else
  function(...) theme_bw()

p1 <- ggplot(CO[!CO$est_seuil_retenu, ],
             aes(hauteur, r_median, group = serie, colour = condition)) +
  geom_hline(yintercept = 0.8, linetype = "dotted") +
  geom_line(linewidth = 0.7, alpha = 0.85) +
  geom_point(data = CO[CO$est_seuil_retenu, ], size = 2.4, shape = 18) +
  facet_wrap(~ espece) +
  labs(x = "hauteur de decoupe", y = "correlation mediane entre membres",
       title = "Coherence des clusters selon la hauteur de decoupe",
       subtitle = paste("Losange : seuil commun retenu.",
                        "Pointille : seuil de coherence de 0,80.")) +
  theme_ici(base_size = 10)
suppressWarnings(ggsave(file.path(D_FIGURES, "doblin_coherence.pdf"), p1,
                        width = 11, height = 6))

for (cle in names(trace)) {
  tr <- trace[[cle]]
  lo <- aggregate(valeur ~ cluster + Time, data = tr, FUN = median)
  p <- ggplot(tr, aes(Time, valeur)) +
    geom_line(aes(group = ID), colour = "grey65", alpha = 0.4,
              linewidth = 0.3) +
    geom_line(data = lo, aes(Time, valeur), colour = "black",
              linewidth = 0.9) +
    facet_wrap(~ cluster) +
    scale_x_continuous(breaks = sort(unique(tr$Time))) +
    labs(x = "jour", y = "log10(frequence) centre sur la lignee",
         title = paste0(cle, " — trajectoires centrees"),
         subtitle = paste("Espace dans lequel Pearson a regroupe les lignees.",
                          "Un faisceau serre = cluster coherent.")) +
    theme_ici(base_size = 9)
  suppressWarnings(ggsave(file.path(D_CLUST, paste0(cle, "_centre.pdf")), p,
                          width = 12, height = 8))
}

log_msg("")
log_msg("figures : ", D_FIGURES, " et ", D_CLUST)

if (exists("log_end")) {
  ok <- tryCatch({ log_end(T_MODULE); TRUE }, error = function(e) FALSE)
  if (!ok) tryCatch(log_end(), error = function(e)
    log_msg("terminé en ",
            round(difftime(Sys.time(), T_MODULE, units = "secs")), " s"))
} else {
  log_msg("terminé en ",
          round(difftime(Sys.time(), T_MODULE, units = "secs")), " s")
}
