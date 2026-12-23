# robustmatrix

<!-- badges: start -->
[![CRAN status](https://www.r-pkg.org/badges/version/robustmatrix)](https://CRAN.R-project.org/package=robustmatrix)
[![R-CMD-check](https://github.com/MarcusMayrhofer/robustmatrix/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/MarcusMayrhofer/robustmatrix/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

Robust estimation of the mean and the row and column covariance matrices of matrix-valued data, i.e.
observations that are p x q matrices with Kronecker covariance structure `cov_col %x% cov_row`.

- `mmcd()`: Matrix Minimum Covariance Determinant (MMCD) estimators, computed with the FastMMCD algorithm
  (parallelised with OpenMP).
- `mmle()`: maximum likelihood estimators (flip-flop algorithm); `cstep()`: C-steps from a given subset.
- `mmd()`: (robust) Mahalanobis distances for outlier detection.
- `matrixShapley()`: Shapley values that decompose the squared Mahalanobis distance into contributions of the
  rows, columns or cells of a matrix, to explain why an observation is outlying.
- `rmatnorm()`: random matrix normal samples; `n_subsets_mmcd()`, `clean_prob_mmcd()`: number of initial
  subsets needed for at least one clean h-subset with a given probability.
- Data sets `weather` (glacier weather at Hoher Sonnblick, 1887-2022) and `darwin` (handwriting tasks for
  Alzheimer's diagnosis).

## Installation

From CRAN:

``` r
install.packages("robustmatrix")
```

Development version from GitHub (needs a C++ compiler, e.g. Rtools on Windows):

``` r
# install.packages("remotes")
remotes::install_github("MarcusMayrhofer/robustmatrix")
```

## Example

``` r
library(robustmatrix)
data(weather)
X <- weather[, , !apply(weather, 3, anyNA)]  # 5 x 12 matrices (variables x months), one per year

set.seed(1)
fit <- mmcd(X)                                  # robust mean, cov_row and cov_col
d <- mmd(X, fit$mu, fit$cov_row, fit$cov_col)   # squared Mahalanobis distances
outliers <- which(d > qchisq(0.99, prod(dim(X)[1:2])))

# cellwise contributions to the outlyingness of the first outlier
shv <- matrixShapley(X[, , outliers[1], drop = FALSE], fit$mu, fit$cov_row, fit$cov_col)
round(shv[, , 1], 1)
```

The vignette reproduces all examples of the paper, including plots: `vignette("MMCD_examples")`.

## Reference

Mayrhofer M, Radojičić U, Filzmoser P (2025). Robust covariance estimation and explainable outlier detection
for matrix-valued data. *Technometrics*, 1-15. <https://doi.org/10.1080/00401706.2025.2475781>

See `citation("robustmatrix")` for citing the package.

## License

GPL-3
