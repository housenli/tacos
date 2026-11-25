# Compiled permutation scans

`taro_scan_1cp()` accepts `backend = "auto"`, `"R"`, or `"Rcpp"`.
The default uses Rcpp when the installed package's shared library is loaded.
Sourcing the R implementation without the shared library keeps the R backend.
An explicit Rcpp request fails if the compiled backend is unavailable.

```r
library(tacos)
set.seed(123)
fast <- taro_scan_1cp(X, y, scan.type = "TaRo.McScan", trunc.lvl = NA,
                     eps = 0.5, detect.thd = NA, num.perm = 500,
                     search.type = "dyadic", backend = "Rcpp")
set.seed(123)
reference <- taro_scan_1cp(X, y, scan.type = "TaRo.McScan", trunc.lvl = NA,
                          eps = 0.5, detect.thd = NA, num.perm = 500,
                          search.type = "dyadic", backend = "R")
all.equal(fast, reference, tolerance = 1e-11)
```

Both implementations support TaRo.McScan, TaRo.QcScan and TaRo.Scan, both public search
modes, fixed or Lepskii truncation, and joint scans with explicit independent
copies. The pure-R grid search remains in `R/taro_scan.R` as `.grid_search_R()`.

## What is accelerated

`src/scan.cpp` implements truncated contrasts, complete grid scans, Lepskii
selection, and the loop over permutation scans. It computes each grid statistic
once per truncation level and reuses it in the pairwise Lepskii comparisons.
It also computes product row norms once per scan, rather than per grid point.
Cached TaRo.McScan statistics require O(levels × grid points × p) memory; TaRo.QcScan
caches scalar scores. Permutation indices require O(n × permutations) memory.

R still computes the effective-rank estimate, generates permutation indices,
performs the final p-value/minP calibration, and refines the detected location.
Keeping index generation in R preserves `RNGkind()`, `sample.kind`, permutation
order (including the original inverse assignment), and final RNG state.
Lepskii selection is repeated separately for every permuted sample. Observed
and permuted grid scores use the same backend, including exact ties.

The compiled backend is single-threaded and requires Rcpp and a C++17 compiler. Floating-point results are compared to tolerance;
bitwise equality across all platforms or numerically borderline inputs is not
promised. No tolerance is added to permutation exceedance/rank comparisons.

## Install and validate

From the package root:

```sh
R CMD build .
R CMD check tacos_0.1.0.tar.gz
```

The package tests compare outputs, per-permutation scores, truncation factors,
grid profiles, locations, p-values, decisions, and RNG states. They cover both
search modes, odd and even input lengths, explicit copies, heavy tails, zeros,
ties, and nonzero subwindows.

After installing the package, run `Rscript tests/scan_rcpp.R` from the repository
root to also check the pure-R fallback when sourcing the package files.

## Scan-type names

Use `scan.type = "TaRo.McScan"`, `"TaRo.QcScan"`, or `"TaRo.Scan"`.
Component list names, permutation-score columns, `selected.scan`, and named
fixed thresholds use the same component names. For example:

```r
detect.thd <- c(TaRo.McScan = 2, TaRo.QcScan = 4)
```
