test_that("tied Aalen–Johansen jumps have the exact influence and variance", {
  time <- c(1, 1, 2, 3)
  status <- c(1, 2, 1, 0)
  fit <- CalcCIC(status, time)
  expect_equal(fit$cic_event, c(0, 1 / 4, 1 / 2, 1 / 2))
  expect_equal(fit$cic_death, c(0, 1 / 4, 1 / 4, 1 / 4))
  expect_equal(fit$se_cic_event[fit$time == 2], 1 / 4)

  order <- c(4, 2, 3, 1)
  expect_equal(CalcCIC(status[order], time[order]), fit)
  expected <- c(1, -1, 1, -1)[order] / 4
  expect_equal(as.numeric(InfluenceCIC(status[order], time[order], 2)), expected)

  status <- rep(c(1, 2), c(4, 6))
  fit <- CalcCIC(status, rep(1, 10))
  expect_equal(tail(fit$var_cic_event, 1), 0.4 * 0.6 / 10)
  expect_equal(mean(InfluenceCIC(status, rep(1, 10), 2)^2), 0.4 * 0.6 / 10)
})

test_that("rate and area variance agree with empirical weight perturbations", {
  time <- c(1, 1, 2, 3, 3, 4)
  status <- c(1, 2, 0, 1, 2, 0)
  n <- length(time)
  tau <- 3.5
  times <- sort(unique(time[time <= tau]))
  weighted_estimate <- function(weights, area) {
    at_risk <- vapply(times, function(t) sum(weights[time >= t]), numeric(1L))
    event <- vapply(times, function(t) sum(weights[time == t & status == 1]), numeric(1L))
    terminal <- vapply(times, function(t) sum(weights[time == t & status != 0]), numeric(1L))
    survival <- head(cumprod(c(1, 1 - terminal / at_risk)), length(times))
    width <- if (area) tau - times else 1
    sum(width * survival * event / at_risk)
  }

  for (area in c(FALSE, TRUE)) {
    eps <- 1e-5
    derivative <- vapply(seq_len(n), function(i) {
      up <- down <- rep(1, n)
      up[i] <- 1 + eps
      down[i] <- 1 - eps
      (weighted_estimate(up, area) - weighted_estimate(down, area)) / (2 * eps)
    }, numeric(1L))
    fit <- CICSummaryCpp(status, time, tau, area, calc_variance = TRUE)
    expect_equal(fit[1L], weighted_estimate(rep(1, n), area), tolerance = 1e-12)
    expect_equal(fit[2L], sum(derivative^2), tolerance = 1e-9)
    if (!area) {
      expect_equal(as.numeric(InfluenceCIC(status, time, tau)),
                   sqrt(n) * derivative, tolerance = 1e-9)
      expect_equal(fit[2L], CalcCIC(status, time)$var_cic_event[4L], tolerance = 1e-12)
    }
  }
})

test_that("CIC inference handles boundary times and validates its inputs", {
  fit <- CalcCIC(c(1, 0), c(0, 0))
  expect_equal(fit$time, 0)
  expect_equal(fit$cic_event, 0.5)
  expect_equal(fit$var_cic_event, 0.125)
  expect_equal(as.numeric(InfluenceCIC(c(1, 0), c(1, 2), 0.5)), c(0, 0))
  expect_error(InfluenceCIC(c(1, 0), c(1, 2), 3), "exceeds observed follow-up")
  expect_error(CalcCIC(c(3, 0), c(1, 2)), "Status must be coded")
  expect_error(CalcCIC(1, c(1, 2)), "equal length")
  expect_error(TabulateEvents(c(1, 0), c(1, NA)), "finite and non-negative")
})

test_that("area uses exact jumps, including jumps close to the horizon", {
  tau <- 4
  time <- c(3.999, tau)
  status <- c(1, 0)
  expect_equal(FindStat(time, status, "AUC", tau), 0.0005, tolerance = 1e-12)
  expect_equal(FindStat(time, status, "AOC", tau), tau - 0.0005, tolerance = 1e-12)
  expect_equal(FindStat(time, status, "AUC", time[1L]), 0)
  expect_equal(FindStat(time, status, "Rate", time[1L]), 0.5)
})

test_that("a quantile attained at the final CIF level is estimable", {
  expect_equal(FindStat(c(1, 2), c(1, 2), "Quantile", 0.5), 1)
  expect_true(is.na(FindStat(c(1, 2), c(1, 2), "Quantile", 0.75)))
})

test_that("risk counts are evaluated just before departures at a tied time", {
  risk <- NARCurve(data.frame(t = c(1, 2, 2), s = c(1, 0, 2)),
                   time_name = "t", status_name = "s")
  expect_equal(risk(c(0, 1, 1.5, 2, 2.5)), c(3, 3, 2, 2, 0))
})
