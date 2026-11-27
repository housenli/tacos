# tacos

tacos stands for **t**runc**a**ted **co**variance **s**canning 🌮.
The R package detects and locates a single change in the regression
coefficients of an ordered, high-dimensional linear model.
`taro_scan_1cp()` offers tail-robust maximum (TaRo.McScan) and quadratic covariance (TaRo.QcScan) scans
and combines them in the sparsity-adaptive version (TaRo.Scan) [1]. `cov_scan_1cp()`
provides covariance scans without truncation [2].

For multiple change points, see the McScan [3] implementation in
[`inferchange`](https://github.com/tobiaskley/inferchange).
Code for extending the other methods to multiple change points will be
released soon.

## References

[1] Cho, H., & Li, H. (2026+). *Tail-robust change point detection and estimation in high-dimensional regression under weak moment assumptions.* Manuscript in preparation.

[2] Cho, H., & Li, H. (2026). *Covariance scanning for adaptively optimal change point detection in high-dimensional linear models.* Forthcoming in *Bernoulli*. [arXiv:2507.02552v4](https://arxiv.org/abs/2507.02552)

[3] Cho, H., Kley, T., & Li, H. (2025). Detection and inference of changes in high-dimensional linear regression with nonsparse structures. *Journal of the Royal Statistical Society Series B: Statistical Methodology*, *87*(5), 1528–1552.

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
  X, y, scan.type = "TaRo.Scan", eps = 1,
  detect.thd = NA, num.perm = 99
)
fit[c("exists.change", "estimated.change", "p.value")]
```

By default, `trunc.fct = NA` selects the truncation factor by Lepskii's rule.
Set `trunc.fct = Inf` to disable truncation.
The fit reports the factor in `truncation.level`. The low-level score and
clipping helpers take the actual clipping cap as `trunc.cap`.
Supply `effect.rank` to use a known effective rank of the design covariance.
By default, the scan estimates it from the sample covariance.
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

AI tools assisted with the C++ implementation and parts of the R code.
OpenAI Codex also helped prepare the repository for release, including the
README, package metadata, and regression test updates.
