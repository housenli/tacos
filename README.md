# tacos

tacos is an R package for detecting and locating a single change in the
regression coefficients of an ordered, high-dimensional linear model.
`taro_scan_1cp()` offers tail-robust maximum and quadratic covariance scans
and combines them in the sparsity-adaptive TaRo.Scan. `cov_scan_1cp()`
provides covariance scans without truncation.

## Installation

Install from the repository root with R and a C++17 toolchain.

```sh
Rscript -e 'install.packages(c("Rcpp", "mvtnorm"))'
R CMD INSTALL .
```

## Example

```r
library(tacos)

set.seed(42)
n <- 80
X <- matrix(rt(n * 6, df = 3), nrow = n)
y <- rt(n, df = 3) + 3 * X[, 1] * (seq_len(n) > 40)

fit <- taro_scan_1cp(
  X, y, scan.type = "TaRo.Scan", trunc.lvl = NA, eps = 1,
  detect.thd = NA, num.perm = 99
)
fit[c("exists.change", "estimated.change", "p.value")]
```

`trunc.lvl = NA` selects the truncation factor by Lepskii's rule.
`detect.thd = NA` calibrates the test by permutation. Interpret
`estimated.change` as a change location when `exists.change` is true.
See `?taro_scan_1cp` and `?cov_scan_1cp` for options and return values.

## Package checks

```sh
R CMD build .
R CMD check tacos_0.1.0.tar.gz
```

See [Compiled permutation scans](RCPP_BACKEND.md) for backend details.
The package is released under the [MIT License](LICENSE.md).

## AI assistance

OpenAI Codex assisted with preparing this repository for release, including
the README, package metadata, and regression test updates.
