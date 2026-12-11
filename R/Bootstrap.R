# Purpose: Bootstrap inference for cumulative incidence summaries.

#' Construct Confidence Interval
#'
#' @param x Bootstrap replicates.
#' @param alpha Two-sided significance level.
#' @return Percentile confidence limits.
BootCI <- function(x, alpha = 0.05) {
  if (any(!is.finite(x))) {
    return(c(lower = NA_real_, upper = NA_real_))
  }
  limits <- stats::quantile(x, probs = c(alpha / 2, 1 - alpha / 2), names = FALSE)
  c(lower = limits[1L], upper = limits[2L])
}

#' Bootstrap Inference
#'
#' @param data Data frame containing time, status, arm, and strata.
#' @param obs_stats Observed difference and ratio.
#' @param sum_stat Summary statistic.
#' @param param Evaluation horizon or quantile probability.
#' @param alpha Two-sided significance level.
#' @param reps Number of bootstrap replicates.
#' @return Bootstrap statistics, percentile intervals, and centered p-values.
BootSim <- function(data, obs_stats, sum_stat, param, alpha, reps) {
  arm0 <- data[data$arm == 0, ]
  arm1 <- data[data$arm == 1, ]
  replicate <- function() {
    boot <- rbind(StratBoot(arm0), StratBoot(arm1))
    contrasts <- SumStats(boot, sum_stat, param)
    c(contrasts, ContrastScale(contrasts))
  }

  draws <- t(vapply(seq_len(reps), function(i) replicate(), numeric(4L)))
  observed <- ContrastScale(obs_stats)
  centered <- sweep(draws[, 3:4, drop = FALSE], 2L, observed, "-")
  pval <- c(CalcP(centered[, 1L], observed[1L]), CalcP(centered[, 2L], observed[2L]))

  diff_ci <- if (is.na(obs_stats[1L])) c(NA_real_, NA_real_) else BootCI(draws[, 1L], alpha)
  ratio_ci <- if (is.na(obs_stats[2L])) c(NA_real_, NA_real_) else BootCI(draws[, 2L], alpha)
  cis <- data.frame(contrast = c("A1-A0", "A1/A0"), est = as.numeric(obs_stats),
                    lower = c(diff_ci[1L], ratio_ci[1L]), upper = c(diff_ci[2L], ratio_ci[2L]))
  sim <- data.frame(boot_diff = draws[, 1L], boot_ratio = draws[, 2L],
                    boot_diff_centered = centered[, 1L], boot_log_ratio_centered = centered[, 2L])
  list(pval = pval, valid_reps = colSums(!is.na(draws[, 3:4, drop = FALSE])),
       cis = cis, sim = sim)
}
