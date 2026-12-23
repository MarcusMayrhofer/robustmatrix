# 2 x 3 matrix normal data; the first round(outliers * n) observations are shifted by 'shift'.
sim_data <- function(n, outliers = 0, shift = 10, seed = 1) {
  set.seed(seed)
  cov_row <- matrix(c(1, 0.5, 0.5, 1), 2)
  cov_col <- matrix(c(3, 2, 1, 2, 3, 2, 1, 2, 3), 3)
  X <- rmatnorm(n, matrix(0, 2, 3), cov_row, cov_col)
  out <- seq_len(round(outliers * n))
  X[, , out] <- X[, , out] + shift
  list(X = X, out = out, cov_row = cov_row, cov_col = cov_col)
}

kron <- function(f) kronecker(f$cov_col, f$cov_row)
rel_diff <- function(a, b) norm(kron(a) - kron(b), "F") / norm(kron(b), "F")
