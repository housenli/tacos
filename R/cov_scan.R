#' Covariance scanning for a single change point
#'
#' @param X Finite numeric design matrix with at least two rows and one column.
#' @param y Finite numeric response with one value per row of X.
#' @param detect.thd Fixed threshold for the maximum score on the search grid
#'   (default 0). Use NA for permutation calibration.
#' @param scan.type One of \code{"McScan"}, \code{"QcScan"} or \code{"OcScan"}.
#' @param search.type \code{"dyadic"} (default) evaluates a dyadic grid and
#'   refines its maximizer with optimistic search. \code{"full"} evaluates
#'   all admissible splits.
#' @param alpha Significance level in [0, 1], used when detect.thd is NA.
#' @param num.perm Positive number of permutations, used when detect.thd is NA.
#' @param bnd Nonnegative boundary parameter, rounded down to an integer.
#'   With n rows and p columns, the defaults are
#'   \code{max(round(2 * log(p * log(n))), 0)} for McScan,
#'   \code{max(round(log(log(n))^3), 0)} for QcScan, and
#'   \code{log(n * p)} for OcScan. Admissible splits range from
#'   \code{bnd + 1} to \code{min(n - bnd, n - 1)}.
#' @details McScan uses the maximum absolute coordinate of the covariance
#'   contrast. QcScan uses its squared Euclidean norm with a centering
#'   correction. OcScan compares the maxima of the squared McScan and
#'   centered QcScan scores after normalization. It localizes each component
#'   separately and selects the larger refined normalized score, with ties
#'   resolved in favor of QcScan. Permutation calibration jointly permutes
#'   design and response rows and repeats the search-grid evaluation.
#' @return A list with sample.size, dimension, scan.type, search.type,
#'   detection.threshold, scan.score (the maximum grid score), exists.change,
#'   and estimated.change (n if no change is detected). Permutation calibration
#'   also returns p.value. A detection adds initial.estimated.change and score
#'   at the final location. For OcScan these refer to the selected component,
#'   identified by selected.scan, and score is normalized.
#' @export
cov_scan_1cp <- function(X, y, detect.thd = 0,
                         scan.type = c("McScan", "QcScan", "OcScan"),
                         search.type = c("dyadic", "full"),
                         alpha = 0.1, num.perm = 100, bnd = NULL) {
  scan.type <- match.arg(scan.type)
  search.type <- match.arg(search.type)
  if (!is.matrix(X) || !is.numeric(X) || nrow(X) < 2L || ncol(X) < 1L ||
      any(!is.finite(X)) || !is.numeric(y) || length(y) != nrow(X) ||
      any(!is.finite(y))) {
    stop("Supply a finite numeric design matrix and one finite response per row.")
  }
  if (length(detect.thd) != 1L ||
      !(is.numeric(detect.thd) || identical(detect.thd, NA))) {
    stop("detect.thd must be a numeric scalar or NA.")
  }
  calibrate <- is.na(detect.thd)
  if (calibrate) {
    if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
        alpha < 0 || alpha > 1) {
      stop("alpha must be between zero and one.")
    }
    if (!is.numeric(num.perm) || length(num.perm) != 1L ||
        !is.finite(num.perm) || num.perm < 1 || num.perm != floor(num.perm)) {
      stop("num.perm must be a positive integer.")
    }
  }

  n <- nrow(X)
  p <- ncol(X)
  if (is.null(bnd)) {
    bnd <- switch(scan.type,
                  McScan = max(round(2 * log(p * log(n))), 0),
                  QcScan = max(round(log(log(n))^3), 0),
                  OcScan = log(n * as.double(p)))
  }
  if (!is.numeric(bnd) || length(bnd) != 1L || !is.finite(bnd) || bnd < 0) {
    stop("bnd must be a finite nonnegative number.")
  }
  bnd <- floor(bnd)
  first <- bnd + 1
  last <- min(n - bnd, n - 1L)
  if (first > last) stop("No admissible split locations. Use a smaller bnd.")
  if (search.type == "dyadic") {
    depth <- max(1, floor(log2(n / max(2 * bnd, 1))))
    probes <- n / 2^seq_len(depth)
    grid <- sort(unique(pmin(pmax(c(floor(probes), ceiling(n - probes)), first), last)))
  } else {
    grid <- seq.int(first, last)
  }

  use.mc <- scan.type != "QcScan"
  use.qc <- scan.type != "McScan"
  Xy <- X * as.numeric(y)
  y.sq <- if (use.qc) as.numeric(y)^2
  design.scale <- if (use.qc) norm(X, "F")^2 / n
  mc.scale <- max(log(p * log(n)), 1)
  qc.scale <- sqrt(max(p * log(log(n)), 1))
  score_function <- function(order) {
    cs <- apply(Xy[order, , drop = FALSE], 2L, cumsum)
    cs.y.sq <- if (use.qc) cumsum(y.sq[order])
    function(k) {
      left <- sqrt((n - k) / n / k)
      right <- sqrt(k / n / (n - k))
      contrast <- (left + right) * cs[k, , drop = FALSE] - tcrossprod(right, cs[n, ])
      mc <- if (use.mc) apply(abs(contrast), 1L, max)
      qc <- if (use.qc) {
        rowSums(contrast^2) -
          design.scale * ((left^2 - right^2) * cs.y.sq[k] + right^2 * cs.y.sq[n])
      }
      scores <- switch(scan.type,
                       McScan = cbind(McScan = mc),
                       QcScan = cbind(QcScan = qc),
                       OcScan = cbind(McScan = mc^2 / mc.scale, QcScan = qc / qc.scale))
      if (any(!is.finite(scores))) stop("Scan scores must be finite. Rescale the inputs.")
      scores
    }
  }

  score_at <- score_function(seq_len(n))
  profile <- score_at(grid)
  scan.score <- max(profile)
  ret <- list(sample.size = n, dimension = p, scan.type = scan.type,
              search.type = search.type, detection.threshold = detect.thd,
              scan.score = scan.score)
  if (calibrate) {
    exceedances <- 0L
    for (b in seq_len(num.perm)) {
      permuted_score <- score_function(sample.int(n))
      exceedances <- exceedances + (max(permuted_score(grid)) >= scan.score)
    }
    ret$p.value <- (exceedances + 1) / (num.perm + 1)
    ret$exists.change <- ret$p.value <= alpha
  } else {
    ret$exists.change <- scan.score > detect.thd
  }
  ret$estimated.change <- n
  if (!ret$exists.change) return(ret)

  initial <- apply(profile, 2L, function(scores) grid[which.max(scores)])
  locations <- initial
  if (search.type == "dyadic") {
    for (j in seq_along(initial)) {
      k <- initial[[j]]
      if (k <= n / 2) {
        a <- floor(k / 2)
        b <- 2 * k
      } else {
        a <- 2 * k - n
        b <- ceiling(k + (n - k) / 2)
      }
      component_score <- function(t) {
        if (t < first || t > last) return(-Inf)
        score_at(t)[1L, j]
      }
      locations[[j]] <- opt_search(a, k, b, component_score)
    }
  }

  refined <- diag(score_at(locations))
  selected <- which.max(refined)
  if (scan.type == "OcScan") {
    if (refined[1L] == refined[2L]) selected <- 2L
    ret$selected.scan <- names(initial)[selected]
  }
  ret$initial.estimated.change <- initial[[selected]]
  ret$estimated.change <- locations[[selected]]
  ret$score <- refined[[selected]]
  ret
}
