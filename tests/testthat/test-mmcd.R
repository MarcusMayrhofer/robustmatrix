test_that("cstep: h_subset is the subset the estimates are computed from", {
  X <- sim_data(200, outliers = 0.2)$X
  set.seed(1)
  f <- cstep(X)
  m <- mmle(X[, , f$h_subset])
  expect_lt(rel_diff(f, m), 1e-8)
  expect_equal(f$det, 3 * determinant(m$cov_row)$modulus[[1]] + 2 * determinant(m$cov_col)$modulus[[1]])
  set.seed(1)
  expect_no_error(cstep(X, max_iter = 150))
})

test_that("mmcd: h-subset size, best_i and det", {
  X <- sim_data(200)$X
  set.seed(1)
  f <- mmcd(X, nsamp = 50)
  expect_length(f$h_subset, 102) # floor((n + floor(p/q + q/p) + 2) / 2)
  expect_equal(f$alpha, 102 / 200)
  expect_equal(f$dets[f$best_i], min(f$dets))
  expect_equal(f$det, min(f$dets))
  expect_true(all(f$h_subset >= 1 & f$h_subset <= 200))
})

test_that("mmcd(alpha = 1) is the MLE", {
  X <- sim_data(200)$X
  f <- mmcd(X, alpha = 1)
  expect_equal(kron(f), kron(mmle(X)))
  expect_length(f$h_subset, 200)
})

test_that("mmcd is reproducible and does not depend on nthreads", {
  for (n in c(150, 700)) { # 700: subsampling for the initial subsets (n > 2 * nmini)
    X <- sim_data(n, outliers = 0.2)$X
    set.seed(3); a <- mmcd(X, nsamp = 30)
    set.seed(3); b <- mmcd(X, nsamp = 30, nthreads = 2)
    expect_identical(a, b)
  }
})

test_that("mmcd flags shifted outliers", {
  d <- sim_data(200, outliers = 0.2)
  set.seed(1)
  f <- mmcd(d$X, nsamp = 50)
  flag <- f$md > qchisq(0.99, 6)
  expect_true(all(flag[d$out]))
  expect_lt(mean(flag[-d$out]), 0.05)
})

test_that("mmcd is close to the truth on clean data, for both consistency factors", {
  d <- sim_data(1000)
  truth <- kronecker(d$cov_col, d$cov_row)
  for (sc in c("quant", "mmd_med")) {
    set.seed(1)
    f <- mmcd(d$X, nsamp = 30, scale_consistency = sc)
    expect_lt(norm(kron(f) - truth, "F") / norm(truth, "F"), 0.15)
  }
})
