# Nombres de Hill : trois façons de compter la diversité.
# Adapté de L. Gauthier et M. Gencel, 3_diversity/1_calculateDiversity.R.

if (!exists("RAREFACTION_CENTILE"))  RAREFACTION_CENTILE  <- 0.10
if (!exists("RAREFACTION_PLANCHER")) RAREFACTION_PLANCHER <- 0.05

# --- les trois indices — fonctions de la référence ---

calculate_q_0 <- function(mat) {
  q_0 <- as.data.frame(colSums(mat > 0))
  colnames(q_0) <- "q_0"
  q_0
}

calculate_q_1 <- function(mat) {
  q_1 <- as.data.frame(exp(sapply(mat, function(x)
    entropy::entropy.empirical(x, unit = "log"))))
  colnames(q_1) <- "q_1"
  q_1
}

calculate_q_inf <- function(mat) {
  colMax <- function(data) sapply(data, max, na.rm = TRUE)
  q_inf <- as.data.frame(1 / colMax(mat))
  colnames(q_inf) <- "q_inf"
  q_inf
}

# --- raréfaction de q0 ---

rarefier_q0 <- function(x, cible) {
  x <- x[x > 0]
  N <- sum(x)
  cible <- round(cible)
  if (!is.finite(cible) || cible < 1) return(NA_real_)
  if (N < cible) return(NA_real_)          # trop creux : pas d'extrapolation
  if (N == cible) return(length(x))
  p_absent <- exp(lchoose(N - x, cible) - lchoose(N, cible))
  sum(1 - p_absent)
}

# --- diversité d'une série ---
format_sample <- function(long) {
  casted <- reshape2::dcast(long, ID ~ Time, value.var = "Reads")
  casted[is.na(casted)] <- 0
  casted
}

diversiteSerie <- function(long, cible_rarefaction = NA_real_,
                           plancher = NA_real_) {

  casted <- format_sample(long)
  m <- as.matrix(casted[, -1])
  temps <- as.numeric(colnames(casted)[-1])

  mat <- as.data.frame(sweep(m, 2, colSums(m, na.rm = TRUE), `/`))

  out <- data.frame(temps = temps,
                    profondeur = colSums(m),
                    q_0 = calculate_q_0(mat)$q_0,
                    q_1 = calculate_q_1(mat)$q_1,
                    q_inf = calculate_q_inf(mat)$q_inf,
                    stringsAsFactors = FALSE)

  out$statut <- "ok"
  if (is.finite(plancher))
    out$statut[out$profondeur < plancher] <- "effondré"
  if (is.finite(cible_rarefaction))
    out$statut[out$statut == "ok" & out$profondeur < cible_rarefaction] <-
      "sous la cible"

  if (isTRUE(RAREFIER_Q0) && is.finite(cible_rarefaction)) {
    out$q_0_raref <- vapply(seq_len(ncol(m)),
                            function(j) rarefier_q0(m[, j], cible_rarefaction),
                            numeric(1))
    out$cible_rarefaction <- round(cible_rarefaction)
  } else {
    out$q_0_raref <- NA_real_
    out$cible_rarefaction <- NA_real_
  }

  out
}

# --- cible de raréfaction ---

cibleRarefaction <- function(import = IMPORT, espece,
                             centile  = RAREFACTION_CENTILE,
                             plancher_frac = RAREFACTION_PLANCHER) {

  cles <- grep(paste0("__", espece, "$"), names(import$brut), value = TRUE)
  if (!length(cles)) return(list(cible = NA_real_, plancher = NA_real_))

  prof <- unlist(lapply(cles, function(k) {
    long <- import$brut[[k]]
    p <- tapply(long$Reads, long$Time, sum)
    setNames(as.numeric(p), paste0(sub(paste0("__", espece), "", k),
                                   "_t", names(p)))
  }))

  med      <- median(prof)
  plancher <- plancher_frac * med
  viables  <- prof[prof >= plancher]
  effondres<- prof[prof <  plancher]

  cible <- round(unname(quantile(viables, centile, names = FALSE)))

  log_msg("  ", espece, " : ", length(prof), " échantillons, ",
          format(round(min(prof)), big.mark = " "), " à ",
          format(round(max(prof)), big.mark = " "),
          " lectures (médiane ", format(round(med), big.mark = " "), ")")
  log_msg("    plancher de viabilité (", round(100 * plancher_frac),
          " % de la médiane) : ", format(round(plancher), big.mark = " "))

  if (length(effondres) > 0) {
    log_msg("    ", length(effondres),
            " échantillon(s) EFFONDRÉ(S) — l'espèce y est quasi absente,")
    log_msg("    aucune diversité n'y est estimable. Ils n'entrent pas dans",
            " le calcul de la cible :")
    for (nm in names(sort(effondres))) {
      log_msg("      ", nm, " : ", format(round(effondres[[nm]]), big.mark = " "),
              " lectures  (", signif(100 * effondres[[nm]] / med, 2),
              " % de la médiane)")
    }
  }

  log_msg("    cible = centile ", round(100 * centile), " des ",
          length(viables), " viables = ", format(cible, big.mark = " "),
          " lectures")

  sous <- viables[viables < cible]
  if (length(sous) > 0) {
    log_msg("    ", length(sous), " viable(s) sous la cible, exclus de la",
            " comparaison raréfiée :")
    log_msg("      ", paste(names(sort(sous)), collapse = ", "))
  }

  list(cible = cible, plancher = plancher,
       n_effondres = length(effondres), n_sous_cible = length(sous))
}

log_msg("fonctions de diversité chargées | centile ",
        round(100 * RAREFACTION_CENTILE), " % | plancher ",
        round(100 * RAREFACTION_PLANCHER), " % de la médiane")
