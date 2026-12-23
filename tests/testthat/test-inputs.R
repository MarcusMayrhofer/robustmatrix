test_that("alpha must be in (0, 1], values below 0.5 warn", {
  X <- sim_data(50)$X
  expect_error(mmcd(X, alpha = 0), "alpha")
  expect_error(mmcd(X, alpha = 1.1), "alpha")
  expect_error(cstep(X, alpha = NA), "alpha")
  set.seed(1)
  expect_warning(cstep(X, alpha = 0.4), "below 0.5")
})

test_that("small alpha: error if h is too small, subsets use at least floor(p/q + q/p) + 2 observations", {
  expect_error(suppressWarnings(mmcd(sim_data(10)$X, alpha = 0.1, adapt_alpha = FALSE)), "Increase alpha")
  expect_error(mmcd(sim_data(2)$X), "n = 2 observations")
  X <- sim_data(1000)$X # subsampling (n > 2 * nmini); floor(0.004 * 333) = 1 < 3 in stage 1
  set.seed(1)
  fit <- suppressWarnings(mmcd(X, alpha = 0.004, adapt_alpha = FALSE, nsamp = 20))
  expect_length(fit$h_subset, 4)
})

test_that("missing or infinite values give an error", {
  X <- sim_data(50)$X
  X[1, 1, 1] <- NA
  expect_error(mmle(X), "missing")
  expect_error(cstep(X), "missing")
  expect_error(mmcd(X), "missing")
  X[1, 1, 1] <- Inf
  expect_error(mmle(X), "infinite")
})

test_that("initial and weight matrices must have matching dimensions; block masks zero the covariances between blocks", {
  X <- sim_data(50)$X
  expect_error(mmle(X, cov_row_init = diag(3)), "cov_row_init")
  expect_error(cstep(X, cov_col_init = diag(2)), "cov_col_init")
  expect_error(mmcd(X, cov_col_init = diag(2)), "cov_col_init")
  expect_error(mmle(X, weight_mat_row = diag(3)), "weight_mat_row")
  expect_error(cstep(X, weight_mat_col = diag(2)), "weight_mat_col")
  expect_error(mmcd(X, weight_mat_col = matrix(1, 3, 2)), "weight_mat_col")
  W <- matrix(c(1, 1, 0, 1, 1, 0, 0, 0, 1), 3)
  fit <- mmle(X, weight_mat_col = W)
  expect_equal(fit$cov_col[W == 0], rep(0, 4))
})

test_that("mmle: too few observations warn or stop", {
  X <- sim_data(3)$X # 2 x 3: steps need n >= 3, guaranteed MLE n >= 4
  expect_warning(mmle(X), "need not exist")
  expect_error(suppressWarnings(mmle(X[, , 1:2])), "at least")
})

test_that("mmle does not depend on nthreads", { # at most 2 threads in tests (CRAN policy)
  X <- sim_data(100)$X
  expect_equal(mmle(X, nthreads = 2), mmle(X))
})

test_that("unknown values of diag and scale_consistency warn and use the default", {
  X <- sim_data(50)$X
  expect_warning(f <- mmle(X, diag = "rows"), "diag must be")
  expect_equal(f, mmle(X))
  expect_no_warning(mmle(X, diag = "rows", silent = TRUE))
  set.seed(1); expect_warning(f <- cstep(X, diag = "rows"), "diag must be")
  set.seed(1); expect_equal(f, cstep(X))
  set.seed(1); expect_warning(f <- mmcd(X, nsamp = 20, diag = "rows"), "diag must be")
  set.seed(1); expect_equal(f, mmcd(X, nsamp = 20))
  set.seed(1); expect_warning(f <- mmcd(X, nsamp = 20, scale_consistency = "quantile"), "scale_consistency must be")
  set.seed(1); expect_equal(f, mmcd(X, nsamp = 20))
})
