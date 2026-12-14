test_that("simulation checks rates and respects deterministic causes", {
  expect_error(GenData(5, 1, 2, -1), "rates")
  expect_error(GenData(5, 1, 2, tau = -1), "horizon")
  expect_equal(GenData(1, 0, 1)$status, 2)
  expect_equal(GenData(4, 1, 0)$status, rep(1, 4))
})
