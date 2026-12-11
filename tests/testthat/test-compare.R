library(testthat)

comparison_fixture <- function() {
  control <- data.frame(
    time = rep(1:5, each = 6L),
    status = rep(c(1L, 1L, 1L, 2L, 0L), each = 6L),
    arm = 0L
  )
  treatment <- transform(control, time = time + 0.5 * (status == 1L), arm = 1L)
  rbind(control, treatment)
}

test_that("CompareCICs returns compCICs object with expected slots.", {
  d <- comparison_fixture()
  withr::local_seed(30)
  out <- CompareCICs(
    time = d$time, status = d$status, arm = d$arm,
    sum_stat = "AUC", param = 5, reps = 100
  )
  expect_s4_class(out, "compCICs")
  expect_equal(slotNames(out), c("cis", "cics", "pvals", "reps", "marg_stats", "stratum_stats"))
  expect_s3_class(out@cis, "data.frame")
  expect_s3_class(out@cics, "data.frame")
  expect_s3_class(out@pvals, "data.frame")
  expect_type(out@reps, "list")
  expect_true(all(c("boot", "perm") %in% names(out@reps)))
})

test_that("CompareCICs p-values are in [0, 1].", {
  d <- comparison_fixture()
  withr::local_seed(31)
  out <- CompareCICs(time = d$time, status = d$status, arm = d$arm, reps = 80)
  expect_true(all(out@pvals$perm_p >= 0 & out@pvals$perm_p <= 1))
  expect_true(out@pvals$boot_p[1] >= 0 && out@pvals$boot_p[1] <= 1)
})

test_that("CompareCICs works with strata.", {
  d <- GenTwoSampleData(n1 = 20, n0 = 20, tau = 5)
  d$strata <- rep(1:2, length.out = nrow(d))
  withr::local_seed(32)
  out <- CompareCICs(
    time = d$time, status = d$status, arm = d$arm, strata = d$strata,
    sum_stat = "Quantile", param = 0.5, reps = 60
  )
  expect_s4_class(out, "compCICs")
  expect_true("strata" %in% names(out@stratum_stats))
})

test_that("CompareCICs works for sum_stat AOC, AUC, Quantile, Rate.", {
  d <- comparison_fixture()
  withr::local_seed(33)
  expected <- list(AOC = c(3.2, 3.5), AUC = c(1.8, 1.5),
                   Quantile = c(3, 3.5), Rate = c(0.6, 0.6))
  for (stat in names(expected)) {
    param <- if (stat == "Quantile") 0.5 else 5
    out <- CompareCICs(
      time = d$time, status = d$status, arm = d$arm,
      sum_stat = stat, param = param, reps = 50
    )
    expect_s4_class(out, "compCICs")
    expect_equal(out@marg_stats$est, expected[[stat]])
  }
})

test_that("CompareCICs rejects invalid sum_stat.", {
  d <- GenTwoSampleData(n1 = 10, n0 = 10, tau = 5)
  expect_error(
    CompareCICs(time = d$time, status = d$status, arm = d$arm, sum_stat = "invalid"),
    "Sum stat not available"
  )
})

test_that("print and show work for compCICs.", {
  d <- GenTwoSampleData(n1 = 15, n0 = 15, tau = 5)
  withr::local_seed(34)
  out <- CompareCICs(time = d$time, status = d$status, arm = d$arm, reps = 30)
  expect_s4_class(out, "compCICs")
  expect_output(print(out), "Marginal Stats")
  expect_output(show(out), "Marginal Stats")
})

test_that("a saved comparison records and prints the methods and supplied horizon", {
  withr::local_seed(35)
  time <- rep(c(1, 2, 4), 2)
  status <- rep(c(1, 2, 0), 2)
  arm <- rep(0:1, each = 3)
  fit <- CompareCICs(time, status, arm, param = 3, alpha = 0.1, reps = 5,
                     perm_method = "studentized")
  saved <- unserialize(serialize(fit, NULL))

  expect_equal(attr(saved, "analysis", exact = TRUE), list(
    sum_stat = "AUC", param = 3, parameter_source = "supplied",
    perm_method = "studentized", confidence_interval_method = "percentile_bootstrap",
    confidence_level = 0.9
  ))
  printed <- paste(utils::capture.output(show(saved)), collapse = "\n")
  expect_match(printed, "Estimand +AUC difference and ratio")
  expect_match(printed, "Horizon +3 \\(supplied by caller\\)")
  expect_match(printed, "Permutation test +Studentized")
  expect_match(printed, "Confidence intervals +90% percentile bootstrap")
})

test_that("printed output distinguishes automatic horizons and default quantiles", {
  withr::local_seed(36)
  time <- rep(1:3, 2)
  status <- rep(c(1, 1, 2), 2)
  arm <- rep(0:1, each = 3)

  fit <- CompareCICs(time, status, arm, reps = 5)
  expect_equal(attr(fit, "analysis")$parameter_source, "observed_follow_up")
  printed <- paste(utils::capture.output(print(fit)), collapse = "\n")
  expect_match(printed, "Horizon +3 \\(selected from observed follow-up\\)")
  expect_match(printed, "Permutation test +Unstudentized \\(exchangeability\\)")

  quantile <- CompareCICs(time, status, arm, sum_stat = "Quantile", reps = 5)
  expect_match(paste(utils::capture.output(print(quantile)), collapse = "\n"),
               "Quantile probability +0.5 \\(default\\)")

  attr(fit, "analysis") <- NULL
  expect_output(show(fit), "Marginal Stats")
})
