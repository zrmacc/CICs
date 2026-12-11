# Purpose: Permutation inference for cumulative incidence summaries.

#' Two-Sided Monte Carlo P-Value
#'
#' @param draws Replicate statistics centered at the null.
#' @param observed Observed statistic on the same scale.
#' @return Monte Carlo p-value, or NA when the statistic is undefined.
CalcP <- function(draws, observed) {
  if (is.na(observed) || !length(draws) || anyNA(draws)) {
    return(NA_real_)
  }
  cutoff <- abs(observed)
  if (is.finite(cutoff)) {
    cutoff <- cutoff * (1 - 64 * .Machine$double.eps)
  }
  (1 + sum(abs(draws) >= cutoff)) / (length(draws) + 1)
}

#' Permutation Inference
#'
#' @param data Data frame containing time, status, arm, and strata.
#' @param obs_stats Observed difference and ratio.
#' @param sum_stat Summary statistic.
#' @param param Evaluation horizon or quantile probability.
#' @param reps Number of permutations.
#' @param studentized Use studentized test statistics?
#' @param obs_statistic Observed test statistics on the chosen scale.
#' @return Permutation statistics and p-values.
PermSim <- function(data, obs_stats, sum_stat, param, reps, studentized = FALSE,
                    obs_statistic = ContrastScale(obs_stats)) {
  replicate <- function() {
    fit <- SumStats(StratPerm(data), sum_stat, param, studentized = studentized)
    if (studentized) {
      c(fit$contrasts, fit$statistic)
    } else {
      c(fit, ContrastScale(fit))
    }
  }

  draws <- t(vapply(seq_len(reps), function(i) replicate(), numeric(4L)))
  pvals <- data.frame(
    contrast = c("A1-A0", "A1/A0"), est = as.numeric(obs_stats),
    perm_p = c(CalcP(draws[, 3L], obs_statistic[1L]), CalcP(draws[, 4L], obs_statistic[2L])),
    perm_reps = colSums(!is.na(draws[, 3:4, drop = FALSE]))
  )
  sim <- data.frame(perm_diff = draws[, 1L], perm_ratio = draws[, 2L],
                    perm_diff_statistic = draws[, 3L], perm_ratio_statistic = draws[, 4L])
  list(pvals = pvals, sim = sim)
}
