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

if (requireNamespace("inferchange", quietly = TRUE)) {
  set.seed(615)
  n <- 100L
  X <- matrix(rnorm(n * 4L), n, 4L)
  y <- 3 * X[, 1L] * (seq_len(n) > 50L) + rnorm(n, sd = 0.5)
  bnd <- 5L
  splits <- seq.int(bnd + 1L, n - bnd)
  score <- refine_stat(X, y, bnd = bnd)
  fit <- cov_scan_1cp(X, y, scan.type = "rOcScan", bnd = bnd)
  preliminary <- cov_scan_1cp(X, y, scan.type = "OcScan", bnd = bnd)
  stopifnot(all(score[-splits] == 0), fit$exists.change,
            identical(fit$initial.estimated.change, preliminary$estimated.change),
            identical(fit$selected.scan, preliminary$selected.scan),
            fit$estimated.change == splits[which.max(score[splits])],
            fit$score == max(score[splits]))

  # The test statistic must refit the preliminary scan and LOPE after each shuffle.
  set.seed(22)
  perm <- cov_scan_1cp(X, y, detect.thd = NA, scan.type = "rOcScan", bnd = bnd,
                       num.perm = 5L, alpha = 1)
  set.seed(22)
  perm_scores <- replicate(5L, {
    order <- sample.int(n)
    max(refine_stat(X[order, , drop = FALSE], y[order], bnd = bnd)[splits])
  })
  stopifnot(perm$p.value == (1 + sum(perm_scores >= fit$scan.score)) / 6)
}
