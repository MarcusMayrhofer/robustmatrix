test_that("mmd equals its definition", {
  d <- sim_data(20)
  mu <- matrix(0.1, 2, 3)
  ref <- apply(d$X, 3, function(x) sum(diag(solve(d$cov_row) %*% (x - mu) %*% solve(d$cov_col) %*% t(x - mu))))
  expect_equal(mmd(d$X, mu, d$cov_row, d$cov_col), ref)
  expect_equal(mmd(d$X[, , 1], mu, d$cov_row, d$cov_col), ref[1])
})

test_that("Shapley values add up to the distances; mu = NULL is the zero mean", {
  d <- sim_data(20)
  mu <- matrix(0, 2, 3)
  md <- mmd(d$X, mu, d$cov_row, d$cov_col)
  shv <- matrixShapley(d$X, mu, d$cov_row, d$cov_col)
  expect_equal(apply(shv, 3, sum), md)
  expect_equal(colSums(matrixShapley(d$X, mu, d$cov_row, d$cov_col, type = "row")), md)
  expect_equal(colSums(matrixShapley(d$X, mu, d$cov_row, d$cov_col, type = "col")), md)
  expect_equal(matrixShapley(d$X, cov_row = d$cov_row, cov_col = d$cov_col), shv)
})

test_that("rmatnorm returns p x q x n arrays", {
  expect_equal(dim(rmatnorm(5, matrix(0, 2, 3), diag(2), diag(3))), c(2, 3, 5))
})

test_that("rmatnorm uses the given variance for p = 1 or q = 1", {
  set.seed(1); z <- rnorm(15)
  for (v in c(0.25, 2.25, 9)) {
    set.seed(1); expect_equal(as.vector(rmatnorm(5, matrix(0, 1, 3), matrix(v), diag(3))), sqrt(v) * z)
    set.seed(1); expect_equal(as.vector(rmatnorm(5, matrix(0, 3, 1), diag(3), matrix(v))), sqrt(v) * z)
  }
})
