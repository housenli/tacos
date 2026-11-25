#' Robust effective rank estimation
#' @param X Numeric matrix with observations in rows and features in columns;
#'   at least 30 complete rows are required.
#' @param delta Confidence parameter strictly between zero and one.
#' @param clip_multiplier Positive multiplier controlling covariance clipping.
#'
effect_rank_robust <- function(X, delta = 0.05,
                               clip_multiplier = 2) {
  X <- as.matrix(X)                 # rows: observations; columns: variables
  if (!is.numeric(X) || anyNA(X) || nrow(X) < 30L)
    stop("X must be a numeric matrix with at least 30 complete rows.")
  if (delta <= 0 || delta >= 1 || clip_multiplier <= 0)
    stop("Check delta and clip_multiplier.")

  N <- nrow(X)
  p <- ncol(X)
  m <- floor(N / 2)

  # Random, disjoint pairs: E[D_i D_i^T] = Sigma.
  ind <- sample.int(N, 2L * m)
  D <- (X[ind[seq.int(1L, 2L * m, by = 2L)], , drop = FALSE] -
          X[ind[seq.int(2L, 2L * m, by = 2L)], , drop = FALSE]) / sqrt(2)

  z <- rowSums(D^2)

  # Median-of-means estimate of tr(Sigma) = E[||D||^2].
  K <- min(ceiling(8 * log(2 / delta)), floor(m / 5))
  group <- rep(seq_len(K), length.out = m)
  trace_hat <- stats::median(vapply(split(z, group), mean, numeric(1)))

  if (trace_hat <= 0)
    stop("Estimated trace is zero; effective rank cannot be estimated.")

  # Clip each rank-one matrix D_i D_i^T by its operator norm ||D_i||^2.
  cutoff <- clip_multiplier * trace_hat *
    sqrt(m / log(2 * p / delta))
  weight <- pmin(1, cutoff / pmax(z, .Machine$double.eps))

  DW <- sweep(D, 1L, sqrt(weight), `*`)
  Sigma_hat <- crossprod(DW) / m
  lambda_hat <- eigen(Sigma_hat, symmetric = TRUE,
                      only.values = TRUE)$values[1L]

  return(list(
    effective_rank = trace_hat / lambda_hat,
    trace = trace_hat,
    largest_eigenvalue = lambda_hat,
    covariance = Sigma_hat,
    clipped_fraction = mean(weight < 1),
    cutoff = cutoff
  ))
}

