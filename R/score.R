#' Element-wise truncation
#' @param M input matrix
#' @param trunc.lvl truncation level
element_trunc <- function(M, trunc.lvl = Inf) {
  return(sign(M)*pmin(abs(M), trunc.lvl))
}

#' Row-wise l2-norm truncation
#' @param M input matrix
#' @param trunc.lvl truncation level
row_norm_trunc <- function(M, trunc.lvl = Inf) {
  scale <- sqrt(rowSums(M^2))
  multiplier <- rep(1, length(scale))
  positive <- (scale > 0)
  if (sum(positive) > 0) {
    multiplier[positive] <- pmin(1, trunc.lvl / scale[positive])
  }
  return(sweep(M, 1, multiplier, "*"))
}

#' Plug-in estimator for effective rank
#' @param M data matrix of rows = samples and columns = features
#'
effect_rank <- function(M) {
  Cov.Mat <- stats::cov(M)
  return(sum(diag(Cov.Mat))/norm(Cov.Mat, "2"))
}

#' Tail-robust TaRo.McScan test statistic
#' @param Xy product of X and y of dimension n times p
#' @param k probe location in (s,e]
#' @param st start index (default s = 0)
#' @param ed end index (default e = n)
#' @param trunc.lvl the location-independence factor in the truncation level (default
#'            no truncation)
#' @param eps (1+eps)-moment condition for both design and additive noise
#'            (default eps = 1)
#' @param output Either "score" for the maximum absolute statistic or
#'   "stat" for the vector of coordinate statistics.
#'
tmcs_stat <- function(Xy, k, st = 0, ed = nrow(Xy), trunc.lvl = Inf, eps = 1,
                      output = c("score", "stat")) {
  if (length(k) != 1L || !is.finite(k) ||
      k != floor(k) || k <= st || k >= ed) {
    stop("k must be an integer strictly between st and ed.")
  }
  output <- match.arg(output)
  fct <- ((k - st)*(ed - k)/(ed - st))^(eps/(1+eps))
  M <- element_trunc(Xy, trunc.lvl)
  stat <- fct * (colMeans(M[(k+1):ed, , drop = FALSE]) -
                       colMeans(M[(st+1):k, , drop = FALSE]))

  if (output == "score") {
    return(max(abs(stat)))
  } else if (output == "stat") {
    return(stat)
  }
}

#' Tail-robust TaRo.QcScan test statistic with sample splitting
#' To keep the grid consistency, we transform every sample index range to the
#' unit interval.
#' @param Xy product of X and y of dimension n times p
#' @param k probe location in (s,e]
#' @param st start index (default s = 0)
#' @param ed end index (default e = n)
#' @param trunc.lvl the location-independence factor in the truncation level (default
#'            no truncation)
#' @param eps (1+eps)-moment condition for both design and additive noise
#'            (default eps = 1)
#' @param output Either "score" for the inner product of the two sample-half
#'   statistics, "project" for the odd-half statistic vector, or "stat" for
#'   the even-half statistic vector.
#'
tqcs_stat <- function(Xy, k, st = 0, ed = nrow(Xy), trunc.lvl = Inf, eps = 1,
                      output = c("score", "project", "stat")) {
  if (k <= st || k > ed) { stop("k should be in (st, ed]!") }
  output <- match.arg(output)
  fct <- ((k - st)*(ed - k)/(ed - st))^(eps/(1+eps))
  # sample splitting
  n <- nrow(Xy)
  oi <- seq(1, n, by = 2) # odd indices
  ei <- seq(2, n, by = 2) # even indices
  k0 <- floor(k/2)
  st0 <- floor(st/2)
  ed0 <- floor(ed/2)
  if (k0 <= st0 || k0 >= ed0) {
    stop("Each sample half must contain observations on both sides of k.")
  }
  left  <- seq.int(st0 + 1L, k0)
  right <- seq.int(k0 + 1L, ed0)
  if (output == "project") {
    Mo <- row_norm_trunc(Xy[oi, , drop = FALSE], trunc.lvl)
    return(fct * (colMeans(Mo[right, , drop = FALSE]) -
                    colMeans(Mo[left, , drop = FALSE])))
  } else if (output == "stat") {
    Me <- row_norm_trunc(Xy[ei, , drop = FALSE], trunc.lvl)
    return(fct * (colMeans(Me[right, , drop = FALSE]) -
                    colMeans(Me[left, , drop = FALSE])))
  } else if (output == "score") {
    Mo <- row_norm_trunc(Xy[oi, , drop = FALSE], trunc.lvl)
    Me <- row_norm_trunc(Xy[ei, , drop = FALSE], trunc.lvl)
    stato <- fct * (colMeans(Mo[right, , drop = FALSE]) -
                      colMeans(Mo[left, , drop = FALSE]))
    state <- fct * (colMeans(Me[right, , drop = FALSE]) -
                      colMeans(Me[left, , drop = FALSE]))
    return(sum(stato*state))
  }
}

