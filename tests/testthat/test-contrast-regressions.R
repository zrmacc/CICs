test_that("degenerate null contrasts give inclusive bootstrap and permutation tails", {
  withr::local_seed(1)
  fit <- CompareCICs(rep(1, 6), rep(1, 6), rep(0:1, each = 3),
                     sum_stat = "Rate", param = 1, reps = 99)
  expect_equal(fit@pvals$est, c(0, 1))
  expect_equal(fit@pvals$perm_p, c(1, 1))
  expect_equal(fit@pvals$boot_p, c(1, 1))
  expect_equal(fit@cis$lower, c(0, 1))
  expect_equal(fit@cis$upper, c(0, 1))

  zero <- CompareCICs(rep(1, 6), rep(2, 6), rep(0:1, each = 3),
                      sum_stat = "Rate", param = 1, reps = 9)
  expect_equal(zero@pvals$perm_p, c(1, NA_real_))
  expect_equal(zero@pvals$boot_p, c(1, NA_real_))
  expect_true(is.na(zero@cis$est[2L]))
})

test_that("permutations count both tails without assuming symmetry", {
  scores <- c(1, 1, 0, 0, 0)
  exact <- vapply(seq_along(scores), function(i) scores[i] - mean(scores[-i]), numeric(1L))
  expect_equal(CalcP(exact[-1L], exact[1L]), 0.4)

  withr::local_seed(1)
  fit <- CompareCICs(rep(1, 5), ifelse(scores == 1, 1, 2), c(1, 0, 0, 0, 0),
                     sum_stat = "Rate", param = 1, reps = 99)
  draws <- fit@reps$perm$perm_diff
  expect_equal(fit@pvals$perm_p[1L], (1 + sum(abs(draws) >= abs(exact[1L]))) / 100)
  expect_gt(fit@pvals$perm_p[1L], 0.2)
})

test_that("studentized permutation uses the tie-aware arm variances", {
  time <- rep(c(1, 2, 3, 4), 2)
  status <- c(1, 2, 2, 0, 1, 1, 2, 0)
  arm <- rep(0:1, each = 4)
  withr::local_seed(10)
  fit <- CompareCICs(time, status, arm, sum_stat = "Rate", param = 2, reps = 20,
                     perm_method = "studentized")
  # By time 2 everyone has either had an event or is still observed.
  p <- c(1 / 4, 2 / 4)
  vars <- p * (1 - p) / 4
  observed <- diff(p) / sqrt(sum(vars))
  stats <- fit@reps$perm$perm_diff_statistic
  expect_equal(fit@pvals$perm_p[1L], CalcP(stats, observed))
  expect_true(any(abs(stats) > 0 & is.finite(stats)))
  expect_error(CompareCICs(time, status, arm, sum_stat = "Quantile",
                           reps = 2, perm_method = "studentized"), "AUC, AOC, and Rate")
})

test_that("undefined stratum quantiles do not change the target populations", {
  time <- c(1, 3, 2, 3, 2, 6, 5, 6)
  status <- c(1, 2, 2, 2, 2, 2, 1, 2)
  strata <- rep(1:2, each = 4)
  arm <- rep(rep(0:1, each = 2), 2)
  withr::local_seed(1)
  fit <- CompareCICs(time, status, arm, strata, sum_stat = "Quantile", param = 0.4,
                     reps = 20)
  expect_equal(fit@stratum_stats$est0, c(1, NA_real_))
  expect_equal(fit@stratum_stats$est1, c(NA_real_, 5))
  expect_true(all(is.na(fit@marg_stats$est)))
  expect_true(all(is.na(fit@pvals$boot_p)))
  expect_true(all(is.na(fit@pvals$perm_p)))
})

test_that("the horizon is supported in each arm-by-stratum cell", {
  time <- c(1, 2, 1, 4, 1, 4, 1, 4)
  status <- rep(c(1, 0), 4)
  arm <- rep(rep(0:1, each = 2), 2)
  strata <- rep(1:2, each = 4)
  withr::local_seed(1)
  fit <- CompareCICs(time, status, arm, strata, sum_stat = "AUC", reps = 5)
  expect_equal(fit@marg_stats$est, c(0.5, 0.5))
  expect_error(CompareCICs(time, status, arm, strata, param = 4, reps = 5),
               "exceeds observed follow-up in an arm-by-stratum cell")
  expect_error(FindStat(c(1, 2), c(1, 0), "AUC", 10), "exceeds observed follow-up")
  expect_equal(FindStat(c(1, 2), c(1, 2), "AUC", 10), 4.5)
  expect_error(CompareCICs(time[-(1:2)], status[-(1:2)], arm[-(1:2)],
                          strata[-(1:2)], reps = 5), "both arms")
})
