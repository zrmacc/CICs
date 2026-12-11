#' Compare CICs Object
#'
#' Defines the object class returned by \code{\link{CompareCICs}}.
#' The \code{analysis} attribute records the summary statistic
#' (\code{sum_stat}), evaluation time or quantile probability (\code{param}),
#' and its source (\code{parameter_source}, one of \code{"supplied"},
#' \code{"observed_follow_up"}, or \code{"default_quantile"}).
#' It also records the permutation method (\code{perm_method}) and the
#' confidence interval method and level (\code{confidence_interval_method}
#' and \code{confidence_level}).
#'
#' @slot cis Confidence intervals. 
#' @slot cics Cumulative incidence curves. 
#' @slot pvals Bootstrap and permutation p-values.
#' @slot reps Bootstrap and permutation statistics. 
#' @slot marg_stats Observed test statistics. 
#' @slot stratum_stats Per-stratum weights and statistics. 
#' 
#' @name compCICs-class
#' @rdname compCICs-class
#' @exportClass compCICs

setClass(
  Class = "compCICs",
  representation = representation(
   cis = "data.frame",
   cics = "data.frame",
   pvals = "data.frame",
   reps = "list",
   marg_stats = "data.frame",
   stratum_stats = "data.frame"
  )
)

# -----------------------------------------------------------------------------
# Print Method
# -----------------------------------------------------------------------------

#' Print Method for Compare CICs Object.
#'
#' Print method for objects of class \code{compCICs}.
#'
#' @param x An object of class \code{compCICs}.
#' @param ... Unused.
#' @export

print.compCICs <- function (x, ...) {
  
  analysis <- attr(x, "analysis", exact = TRUE)
  if (!is.null(analysis)) {
    estimand <- switch(analysis$sum_stat,
      AUC = "AUC difference and ratio",
      AOC = "Area-over-the-curve difference and ratio",
      Rate = "Cumulative incidence difference and ratio",
      Quantile = "Quantile difference and ratio"
    )
    parameter_label <- if (analysis$sum_stat == "Quantile") "Quantile probability" else "Horizon"
    parameter_source <- switch(analysis$parameter_source,
      supplied = "supplied by caller",
      observed_follow_up = "selected from observed follow-up",
      default_quantile = "default"
    )
    permutation_label <- switch(analysis$perm_method,
      exchangeable = "Unstudentized (exchangeability)",
      studentized = "Studentized"
    )
    interval_label <- switch(analysis$confidence_interval_method,
      percentile_bootstrap = "percentile bootstrap"
    )
    labels <- c("Estimand", parameter_label, "Permutation test", "Confidence intervals")
    values <- c(
      estimand,
      paste0(format(analysis$param, trim = TRUE), " (", parameter_source, ")"),
      permutation_label,
      paste0(format(100 * analysis$confidence_level, trim = TRUE), "% ", interval_label)
    )
    cat(sprintf("%-23s %s\n", labels, values), "\n", sep = "")
  }

  # Stats.
  cat('Marginal Stats:\n')
  show(x@marg_stats)
  cat('\n\n')
  
  # CIs.
  cat('CIs:\n')
  show(x@cis)
  cat('\n\n')
  
  # P-values.
  cat('P-values:\n')
  show(x@pvals)
  cat('\n\n')
  
  # Weights.
  cat('Stratum Stats:\n')
  show(x@stratum_stats)
  cat('\n\n')

}

# -----------------------------------------------------------------------------
# Show Method
# -----------------------------------------------------------------------------

#' Show Method for Compare CICs Object
#'
#' @param object An object of class \code{compCICs}.
#' @rdname fit-method
#' @importFrom methods show

setMethod(
  f = "show",
  signature = c(object = "compCICs"),
  definition = function (object) {print.compCICs(x = object)}
)

