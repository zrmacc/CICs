# Purpose: Functions to perform bootstrap inference on the difference in AUCs
# between two cumulative incidence curves.

# Internal: step function from CIC (times, probs).
.stepfun_cic <- function(times, probs) {
  stats::stepfun(x = times, y = c(0, probs))
}

#' Find Area Under the Cumulative Incidence Curve.
#'
#' @param times CIC times.
#' @param probs CIC probabilities.
#' @param tau Truncation time.
#' @return Numeric.
FindAUC <- function(times, probs, tau) {
  sum(diff(c(0, probs)) * pmax(tau - times, 0))
}


#' Find Area Over the Cumulative Incidence Curve.
#'
#' @param times CIC times.
#' @param probs CIC probabilities.
#' @param tau Truncation time.
FindAOC <- function(times, probs, tau) {
  area <- tau - FindAUC(times, probs, tau)
  return(area)
}


#' Find Event Rate at Time tau.
#'
#' @param times CIC times.
#' @param probs CIC probabilities.
#' @param tau Event time.
FindRate <- function(times, probs, tau) {
  .stepfun_cic(times, probs)(tau)
}


#' Find Quantile of Cumulative Incidence Curve.
#'
#' @param times CIC times.
#' @param probs CIC probabilities.
#' @param q Quantile.
FindQuantile <- function(times, probs, q) {
  if (q == 0) {
    return(0)
  }
  # Accumulating jumps can leave a reached probability just below q.
  reached <- which(probs >= q * (1 - 8 * .Machine$double.eps))
  if (length(reached)) times[reached[1L]] else NA_real_
}


# -----------------------------------------------------------------------------

#' Find Summary Statistic
#' 
#' Calculate a summary statistic from a cumulative incidence curve. 
#'
#' @param time Observation time.
#' @param status Status indicator.
#' @param sum_stat Summary statistic, from among 'AUC', 'Quantile', 'Rate'.
#' @param param Either the truncation time, if `sum_stat` is 'AUC' or 'Rate', or 
#'   the quantile probability, if `sum_stat` is 'Quantile'.
#'   A quantile is the earliest time at which the fitted incidence reaches the
#'   given probability. It is missing if the fitted incidence falls short.
#' @return Numeric summary statistic.
#' @export 
FindStat <- function(
  time,
  status,
  sum_stat,
  param
) {
  
  sum_stat <- match.arg(sum_stat, c("AOC", "AUC", "Quantile", "Rate"))
  ValidateCICVectors(time, status)
  ValidateCICParam(param, sum_stat)
  if (sum_stat != "Quantile" && !CICHasSupport(time, status, param)) {
    stop("The evaluation time exceeds observed follow-up with remaining event-free survival.",
         call. = FALSE)
  }
  EstimateStat(time, status, sum_stat, param)[1L]
}

ValidateCICVectors <- function(time, status) {
  if (!is.numeric(time) || !length(time) || any(!is.finite(time) | time < 0)) {
    stop("Observation times must be finite and non-negative.", call. = FALSE)
  }
  if (!is.numeric(status) || length(status) != length(time) ||
      any(!status %in% c(0, 1, 2))) {
    stop("Status must have one value coded 0, 1, or 2 per observation.", call. = FALSE)
  }
}

ValidateCICParam <- function(param, sum_stat) {
  if (!is.numeric(param) || length(param) != 1L || !is.finite(param) || param < 0) {
    stop("The evaluation parameter must be one finite non-negative number.", call. = FALSE)
  }
  if (sum_stat == "Quantile" && param > 1) {
    stop("The quantile probability must be between 0 and 1.", call. = FALSE)
  }
}

CICHasSupport <- function(time, status, tau) {
  last <- max(time)
  tau <= last || !any(status[time == last] == 0)
}

EstimateStat <- function(time, status, sum_stat, param, studentized = FALSE) {
  if (sum_stat == "Quantile") {
    fit <- CalcCIC(status, time)
    return(c(FindQuantile(fit$time, fit$cic_event, param), NA_real_))
  }
  fit <- CICSummaryCpp(status, time, param, sum_stat != "Rate", studentized)
  if (sum_stat == "AOC") {
    fit[1L] <- param - fit[1L]
  }
  fit
}

CICGroups <- function(data) {
  strata <- sort(unique(data$strata))
  k <- length(strata)
  stratum <- match(data$strata, strata)
  group <- stratum + k * data$arm
  rows <- split(seq_len(nrow(data)), factor(group, levels = seq_len(2L * k)))
  list(strata = strata, rows = rows, weights = tabulate(stratum, k) / nrow(data))
}

CICRatio <- function(numerator, denominator) {
  ratio <- numerator / denominator
  ratio[!is.finite(ratio) | is.na(denominator) | denominator <= 0] <- NA_real_
  ratio
}

ContrastScale <- function(contrasts) {
  ratio <- unname(contrasts[2L])
  log_ratio <- if (is.finite(ratio) && ratio > 0) log(ratio) else NA_real_
  c(diff = unname(contrasts[1L]), ratio = log_ratio)
}

Studentize <- function(estimate, variance) {
  if (is.na(estimate) || is.na(variance)) {
    return(NA_real_)
  }
  if (variance == 0) {
    return(if (estimate == 0) 0 else sign(estimate) * Inf)
  }
  estimate / sqrt(variance)
}

#' Calculate Difference and Ratio in Summary Stats
#'
#' @param data Data frame containing time, status, arm, and strata.
#' @param sum_stat Summary statistic, among AOC, AUC, Quantile, and Rate.
#' @param param Evaluation horizon or quantile probability.
#' @param return_strata Return fitted curves and per-stratum summaries?
#' @param studentized Calculate the studentized contrast statistics?
#' @return The contrasts, with optional studentized statistics and fitted curves.
SumStats <- function(data, sum_stat = "AUC", param, return_strata = FALSE,
                     studentized = FALSE) {
  design <- CICGroups(data)
  k <- length(design$strata)
  n <- lengths(design$rows)
  fits <- vapply(design$rows, function(i) {
    if (!length(i)) {
      return(c(NA_real_, NA_real_))
    }
    EstimateStat(data$time[i], data$status[i], sum_stat, param, studentized)
  }, numeric(2L))
  est <- matrix(fits[1L, ], ncol = 2L)
  marginal <- colSums(design$weights * est)
  contrasts <- c(diff = marginal[2L] - marginal[1L],
                 ratio = CICRatio(marginal[2L], marginal[1L]))

  if (!return_strata && !studentized) {
    return(contrasts)
  }

  statistic <- ContrastScale(contrasts)
  if (studentized) {
    marginal_var <- colSums(design$weights^2 * matrix(fits[2L, ], ncol = 2L))
    log_ratio_var <- if (all(is.finite(marginal) & marginal > 0)) {
      sum(marginal_var / marginal^2)
    } else {
      NA_real_
    }
    statistic <- c(diff = Studentize(statistic[[1L]], sum(marginal_var)),
                   ratio = Studentize(statistic[[2L]], log_ratio_var))
  }
  out <- list(contrasts = contrasts, statistic = statistic)

  if (return_strata) {
    out$curves <- do.call(rbind, lapply(seq_along(design$rows), function(group) {
      i <- design$rows[[group]]
      data.frame(strata = data$strata[i[1L]], arm = data$arm[i[1L]],
                 CalcCIC(data$status[i], data$time[i]))
    }))
    out$marg_stats <- data.frame(arm = 0:1, stat = sum_stat,
      n = colSums(matrix(n, ncol = 2L)), est = marginal)
    out$stratum_stats <- data.frame(strata = design$strata, weight = design$weights,
      stat = sum_stat, n0 = n[seq_len(k)], n1 = n[k + seq_len(k)],
      est0 = est[, 1L], est1 = est[, 2L], diff = est[, 2L] - est[, 1L],
      ratio = CICRatio(est[, 2L], est[, 1L]))
  }
  out
}
