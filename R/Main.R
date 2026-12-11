#' Inference on CICs
#'
#' Inference for the difference and ratio in summary statistics comparing
#' two CICs. 
#'
#' @param time Observation time.
#' @param status Event status. The event coded as 1 is assumed to be the event
#'   of interest.
#' @param arm Arm, assumed to have two levels, coded 0/1.
#' @param strata Optional stratification factor. 
#' @param sum_stat Summary statistic, from among 'AOC', 'AUC', 'Quantile', 'Rate'.
#' @param param Evaluation time for AOC, AUC, and Rate. Defaults to the
#'   smallest maximum follow-up across arm-by-stratum cells. For Quantile,
#'   supply a probability (default 0.5).
#' @param reps Number of bootstrap and permutation replicates, each.
#' @param alpha Two-sided significance level.
#' @param perm_method Use `"exchangeable"` for an unstudentized permutation
#'   test under within-stratum exchangeability, or `"studentized"` for an
#'   asymptotic test of equal AUC, AOC, or Rate under its regularity conditions.
#' @details Stratum summaries use the same pooled sample proportions in both
#'   arms. Stratum-specific quantiles are the first times that their fitted
#'   curves reach the requested probability. Their weighted mean is a mean of
#'   stratum quantiles. If a stratum quantile is missing, the corresponding
#'   marginal summary is missing.
#'
#'   The bootstrap p-values use centered differences and log ratios.
#'   Use a prespecified evaluation time for confirmatory inference. The chosen
#'   time is held fixed in resampling. Each resampled step curve retains its
#'   final level if the resample ends sooner.
#'   Permutations preserve arm counts within strata. The exchangeable method
#'   requires exchangeability of the records under the null or the matching
#'   treatment assignment design under a sharp null. Equality of summaries can
#'   hold with different event and censoring distributions. The studentized
#'   method addresses this weaker null for smooth summaries with independent
#'   censoring within each arm and stratum and positive asymptotic variance.
#'
#'   Percentile intervals and resampling tests require defined statistics for
#'   the observed data and every draw. The ratio interval requires a positive
#'   denominator. The log-ratio tests require positive estimates in both arms.
#'   The p-value table gives the number of defined draws on each test scale.
#' @export
#' @return Object of class \code{\link[=compCICs-class]{compCICs}} with analysis settings in
#'   the \code{analysis} attribute and the slots below.
#' \itemize{
#'   \item `@cis`: Observed difference and ratio for the selected summary, with confidence intervals.
#'   \item `@cics`: Cumulative incidence curves. 
#'   \item `@pvals`: Bootstrap and permutation p-values.
#'   \item `@reps`: Bootstrap and permutation realizations of the test statistics. 
#'   \item `@marg_stats`: Marginal test statistics. 
#'   \item `@stratum_stats`: Stratum test statistics.
#' }
CompareCICs <- function(
  time, 
  status, 
  arm, 
  strata = NULL,
  sum_stat = 'AUC',
  param = NULL,
  reps = 2000, 
  alpha = 0.05,
  perm_method = c("exchangeable", "studentized")
) {
  
  if (length(sum_stat) != 1L || !sum_stat %in% c("AOC", "AUC", "Quantile", "Rate")) {
    stop("Sum stat not available.", call. = FALSE)
  }
  perm_method <- match.arg(perm_method)
  studentized <- perm_method == "studentized"
  if (studentized && sum_stat == "Quantile") {
    stop("Studentized permutation is available for AUC, AOC, and Rate.", call. = FALSE)
  }
  ValidateCICVectors(time, status)
  if (!is.numeric(arm) || length(arm) != length(time) || !all(arm %in% 0:1) ||
      length(unique(arm)) != 2L) {
    stop("Supply both arms, coded 0 and 1, with one value per observation.", call. = FALSE)
  }
  if (is.null(strata)) {
    strata <- rep(1L, length(time))
  }
  if (!is.atomic(strata) || length(strata) != length(time) || anyNA(strata)) {
    stop("Supply a non-missing stratum for each observation.", call. = FALSE)
  }
  if (!is.numeric(reps) || length(reps) != 1L || !is.finite(reps) ||
      reps < 1 || reps != floor(reps)) {
    stop("The number of replicates must be a positive integer.", call. = FALSE)
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 1) {
    stop("Alpha must be strictly between 0 and 1.", call. = FALSE)
  }

  data <- data.frame(time, status, arm, strata)
  data <- data[order(time), , drop = FALSE]
  design <- CICGroups(data)
  sizes <- lengths(design$rows)
  if (any(sizes == 0L)) {
    stop("Each stratum must contain observations from both arms.", call. = FALSE)
  }
  if (studentized && any(sizes < 2L)) {
    stop("Studentized permutation requires at least two observations in every arm-by-stratum cell.",
         call. = FALSE)
  }
  parameter_source <- "supplied"
  if (is.null(param)) {
    param <- if (sum_stat == "Quantile") {
      parameter_source <- "default_quantile"
      0.5
    } else {
      parameter_source <- "observed_follow_up"
      min(vapply(design$rows, function(i) max(data$time[i]), numeric(1L)))
    }
  }
  ValidateCICParam(param, sum_stat)
  if (sum_stat != "Quantile") {
    supported <- vapply(design$rows, function(i) {
      CICHasSupport(data$time[i], data$status[i], param)
    }, logical(1L))
    if (!all(supported)) {
      stop("The evaluation time exceeds observed follow-up in an arm-by-stratum cell with remaining event-free survival.",
           call. = FALSE)
    }
  }

  obs <- SumStats(data, sum_stat, param, return_strata = TRUE, studentized = studentized)
  boot <- BootSim(data, obs$contrasts, sum_stat, param, alpha, reps)
  perm <- PermSim(data, obs$contrasts, sum_stat, param, reps,
                  studentized = studentized, obs_statistic = obs$statistic)

  pvals <- perm$pvals
  pvals$boot_p <- boot$pval
  pvals$boot_reps <- boot$valid_reps
  # Output
  out <- methods::new(
    Class = 'compCICs',
    cis = boot$cis,
    cics = obs$curves,
    reps = list("boot" = boot$sim, "perm" = perm$sim),
    pvals = pvals,
    marg_stats = obs$marg_stats,
    stratum_stats = obs$stratum_stats
  )
  attr(out, "analysis") <- list(
    sum_stat = sum_stat,
    param = param,
    parameter_source = parameter_source,
    perm_method = perm_method,
    confidence_interval_method = "percentile_bootstrap",
    confidence_level = 1 - alpha
  )
  return(out)
}
