test_that("flip-flop converges to the MLE within tol", {
  X <- sim_data(200)$X
  f <- mmle(X)
  ref <- mmle(X, tol = 1e-12)
  expect_lte(f$norm, 1e-6)
  expect_lt(rel_diff(f, ref), 1e-5)
  expect_equal(f$mu, apply(X, 1:2, mean))
  expect_equal(f$cov_row %*% f$cov_row_inv, diag(2))
})

test_that("stopping rule does not depend on the scale of the data", {
  X <- sim_data(200)$X
  f1 <- mmle(X)
  f2 <- mmle(X * 1000)
  expect_equal(f1$iterations, f2$iterations)
  expect_equal(kron(f2), 1e6 * kron(f1), tolerance = 1e-8)
})
