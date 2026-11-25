library(tacos)

# A single exact jump in the design-response products.
n <- 40L
change <- 20L
X <- matrix(rep(c(-1, 1), n / 2L), ncol = 1L)
y <- X[, 1] * (seq_len(n) > change)

for (method in c("McScan", "QcScan", "OcScan")) {
  for (search in c("dyadic", "full")) {
    fit <- cov_scan_1cp(X, y, scan.type = method, search.type = search)
    stopifnot(fit$exists.change, fit$estimated.change == change)

    null <- cov_scan_1cp(
      X, rep(0, n), scan.type = method, search.type = search,
      detect.thd = NA, num.perm = 9
    )
    stopifnot(!null$exists.change, null$estimated.change == n, null$p.value == 1)
  }
}
