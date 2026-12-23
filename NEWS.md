# robustmatrix 0.2.0

## Changes that may affect results

* `mmcd()`: the C-steps now use the intended h-subset size. The adapted `alpha = h/n` was stored in
  single precision, and `cstep()` recomputed `floor(alpha * n)`, which could give `h - 1`. For example,
  with 2 x 3 matrices and n = 100, 200 or 1000, 51, 101 or 501 observations were used instead of 52,
  102 or 502.
* `mmle()`, `cstep()`, `mmcd()`: the flip-flop algorithm now stops when the relative change of
  K = `cov_col %x% cov_row` between two successive iterations, ||K_old^(-1/2) K K_old^(-1/2) - I||_F / sqrt(p*q),
  is below the new argument `tol` (default 1e-6). Previously it stopped when the absolute squared
  Frobenius norm of this change was at most 0.001. That rule depended on the scale of the data and was
  computed as a difference of large terms, which could even become negative. The new rule does not depend
  on the scale of the data or on linear transformations of its rows and columns. The `norm` element returned
  by `mmle()` now reports this relative change. `max_iter` (100) is unchanged.
* `cstep()`, `mmle()`: the minimal subset size is now `floor(p/q + q/p) + 2`, as in the paper and in
  `mmcd()`, `clean_prob_mmcd()` and `n_subsets_mmcd()`. Previously it was `ceiling(p/q + q/p) + 2`, so the
  elemental starting subsets were one observation larger whenever p != q. The warning thresholds of
  `mmle()` and `cstep()` changed accordingly.
* `mmcd(scale_consistency = "mmd_med")`: the reweighted estimator is now rescaled so that the median of the
  final squared distances equals the chi-square median. Previously the raw, already rescaled distances
  were used, so the reweighted consistency factor was always 1 and the reweighted covariance was too small
  (about 5% on clean simulated 2 x 3 data). `scale_consistency = "quant"` (the default) is unaffected.
* `mmcd(alpha = 1)`: without trimming the MMCD estimator is the MLE, so `mmcd()` now computes it directly
  with `mmle()` and returns it in the usual output structure: all observations in `h_subset`, the objective
  in `det`, no reweighting and consistency factors of 1. Previously `nsamp` identical searches were run,
  `h_subset` was empty and `det` was 0. `cstep(alpha = 1)` now also returns all observations in `h_subset`
  and the objective in `det`.

## New features

* `mmcd()`, `cstep()`: `alpha` may now be any value in (0, 1]. Values below 0.5 give a warning, since the
  h-subset may then contain less than half of the observations. Values outside (0, 1], or `NA`, give an error.
* `mmle()`, `cstep()`, `mmcd()`: new argument `tol`, the convergence tolerance of the flip-flop algorithm
  (see above).

## Bug fixes

* `mmcd()`: the random initial subsets are drawn before the parallel computations, so results are reproducible
  with `set.seed()` and the same for every `nthreads`. With `nthreads = 1` they are unchanged.
* `mmle()`, `cstep()`, `mmcd()`: no R objects, R warnings or R random numbers are used inside the OpenMP threads
  any more, and errors from parallel C-steps are collected safely. Before, e.g.
  `mmcd(X, nthreads = 8, cov_row_init = diag(p), cov_col_init = diag(q))` could fail with "stack imbalance"
  or crash R.
* `mmcd()`: a user interrupt stops the computation like any R interrupt, after the running C-steps have finished.
  Before, the remaining C-steps were skipped and their empty results were used further.
* `mmle()`, `cstep()`, `mmcd()`: data with missing or infinite values give an error.
* `mmle()`, `cstep()`, `mmcd()`: `cov_row_init`, `cov_col_init`, `weight_mat_row` and `weight_mat_col` of the
  wrong dimension give an error.
* `mmcd()`: for n > 2 * `nmini` and very small `alpha`, the h-subsets of the first two initialisation stages
  (on subsets of the data) contain at least `floor(p/q + q/p) + 2` observations. Before, `mmcd()` stopped with
  "mmcd error in first initialization" although h on the full data was large enough.
* `mmcd()`: the error for a too small h-subset reports h, `alpha` and n, with a separate error if n itself is
  too small.
* `nthreads <= 0` uses all available threads (before only `nthreads < 0`).
* `cstep()`, `mmcd()`: `max_iter` (`max_iter_cstep`) above 100 no longer writes past an internal vector of length 100.
* `matrixShapley()`: `mu = NULL` (zero mean) works.
* `rmatnorm()`: correct for p = 1 or q = 1. Before, a 1 x 1 matrix `cov_row` or `cov_col` with a variance in
  [1, 4) was silently replaced by 1, and other variances gave an error.
* `cstep()`, `mmcd()`: unknown values of `diag` give a warning, as in `mmle()`; they are treated as "none", as before.
* `mmcd()`: unknown values of `scale_consistency` give a warning and are replaced by "quant". Before, the estimates
  were silently not rescaled.
* `mmcd()`: `best_i` is a 1-based index into `dets` and `iterations` (it was 0-based).
* `cstep()`, `mmcd()`: `h_subset` is the h-subset that the returned raw estimates are computed from. Before, it
  was the next one (the h observations with the smallest distances under these estimates), which can differ
  when the C-steps stop. The estimates themselves are unchanged.
* `mmle()`, `cstep()`: the warning for fewer observations than `floor(p/q + q/p) + 2` explains that the
  flip-flop steps still work but the MLE need not exist or be unique.

## Documentation

* `alpha`, `h_init`, `tol` (`cstep()`, `mmcd()`, `mmle()`) and the `norm` value of `mmle()` describe the new
  behaviour.
* `weight_mat_row`, `weight_mat_col` (`mmle()`, `cstep()`, `mmcd()`): they must be positive semidefinite with a
  positive diagonal (was documented as positive definite, which excludes 0/1 block masks), and they are ignored
  for a covariance matrix estimated as diagonal (`diag`).
* `rmatnorm()`: typo in the description of the return value fixed.
* `mmle()`: `cov_col_init` is a q x q matrix (was documented as p x p).
* `cstep()`: `md` and `md_raw` are no longer listed as return values (they were never returned). `cstep()`, `mmcd()`:
  `det` is the log-determinant (was documented as the determinant).
* `weather`: the data cover 1887 to 2022 (was documented as 1891 to 2022). `darwin`: the features "Mean Speed in
  air" and "Mean Jerk in air" were missing from the list.
* Typos fixed in the documentation, the vignette, the package description and a progress message.
* `citation("robustmatrix")` now reports the installed package version and its year.

## Internal

* Source code on GitHub: https://github.com/MarcusMayrhofer/robustmatrix (`URL` and `BugReports` in DESCRIPTION,
  README.md).
* Added tests (testthat).
* Removed `R/matrix_qda.R`, which contained only commented-out code.
* Default values of internal `Rcpp::Nullable` arguments are `R_NilValue` instead of `NULL`.
* Development of this release used AI coding assistance (Claude, Anthropic) for code review and implementation;
  all changes were directed and reviewed by the author.

# robustmatrix 0.1.5 (2026-03-24)

## New features

* `mmle()`, `cstep()`, `mmcd()`: new arguments `weight_mat_row` and `weight_mat_col`. These weight matrices
  are multiplied elementwise with the row- and columnwise covariance estimates in each flip-flop iteration.
* `mmcd()`: new argument `display_progress` shows progress bars for the three stages of the algorithm.
  Computations can be interrupted by the user. New dependency: RcppProgress (LinkingTo).
* `rmatnorm()`: new argument `sqrt`. If `TRUE`, `cov_row` and `cov_col` are taken as square roots of the
  covariance matrices.

## Bug fixes

* `mmcd()`: errors in individual C-steps are now caught for each starting subset. Their messages are printed,
  followed by an error naming the stage. Previously one try/catch enclosed each whole OpenMP loop, so an error
  inside a C-step left the parallel region uncaught, which typically terminates the R session.

# robustmatrix 0.1.4 (2025-05-14)

## New features

* `mmle()`, `cstep()`, `mmcd()`: new arguments `cov_row_init` and `cov_col_init` (starting values for the
  flip-flop algorithm) and `diag` (`"none"`, `"row"`, `"col"` or `"both"`; estimate only the diagonal of the
  respective covariance matrices).
* `mmle()`: new argument `nthreads` to parallelise the flip-flop updates with OpenMP.
* `mmcd()`: new arguments `nmini` (default 300) and `nsub_pop` (default 1500) control the subsampling used for
  initialisation when n > 2 * `nmini`. These values were previously fixed.

## Bug fixes

* `mmcd()`: the consistency factors (`scale_consistency = "quant"`) used integer division in the
  chi-square/gamma shape parameter `p*q/2 + 1`. For odd `p*q` the raw and reweighted consistency factors were
  wrong. Results change whenever `p*q` is odd.

## Other changes

* Covariance updates and Mahalanobis distances are computed via Cholesky factors. Results may differ at the
  level of rounding errors.
* The reference to the MMCD paper now points to Technometrics (2025), also in `citation("robustmatrix")`.
* Extended example for `matrixShapley()`.

# robustmatrix 0.1.3 (2024-10-17)

## Bug fixes

* `mmle()`: the returned `cov_row_inv` and `cov_col_inv` are now the exact inverses of the returned
  covariance matrices. Previously, `cov_col_inv` was the rescaled inverse from the previous iteration, which
  also affected distances computed from it, e.g. in `cstep()` and `mmcd()`.
* `mmle()`: the row- and columnwise covariance updates are symmetrised.

## Other changes

* Added `inst/CITATION`. The MMCD paper is cited as arXiv:2403.03975.

# robustmatrix 0.1.2 (2024-01-29)

* `cstep()`, `mmcd()`: `h_subset` and `h_subset_reweighted` are now 1-based indices, as usual in R.
  Previously they were 0-based.

# robustmatrix 0.1.1 (2024-01-18)

* Portability: removed the includes of `immintrin.h` and `omp.h`, and the OpenMP pragmas are only used if
  OpenMP is available, so the package also builds without OpenMP and on non-x86 platforms.
* Removed an empty `export()` directive from NAMESPACE.
* Minor documentation changes.

# robustmatrix 0.1.0 (2024-01-16)

* First CRAN release: `mmle()` (matrix normal MLE via the flip-flop algorithm), `mmcd()` (MMCD estimators via the
  FastMMCD algorithm), `cstep()`, `mmd()` (matrix Mahalanobis distances), `matrixShapley()` (cell-, row- and
  columnwise Shapley values), `rmatnorm()`, `clean_prob_mmcd()` and `n_subsets_mmcd()`; data sets `weather` and
  `darwin`; vignette `MMCD_examples`.
