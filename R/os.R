#' Optimistic search
#' @param s start index
#' @param t probe index
#' @param e end index
#' @param score.fun function gives score at probe point t
#' @param comp.fun Optional function of two probe locations returning a
#'   nonnegative value when the first is preferred. Defaults to the difference
#'   between their scores.
#' @param min.len minimal length for exhaustive search
#'
opt_search <- function(s, t, e, score.fun, comp.fun, min.len = 5) {
  if (missing(comp.fun)) {
    comp.fun <- function (ta, tb) {
      return(score.fun(ta) - score.fun(tb))
    }
  }
  if (e - s <= min.len) {
    k = (s + 1):(e - 1)
    return(k[which.max(sapply(k, score.fun))])
  } else if (e - t > t - s) {
    w = ceiling(e - (e - t)/2)
    if (comp.fun(w, t) >= 0) {
      return(opt_search(t, w, e, score.fun, comp.fun, min.len))
    } else {
      return(opt_search(s, t, w, score.fun, comp.fun, min.len))
    }
  } else {
    w = floor(s + (t - s)/2)
    if (comp.fun(w, t) >= 0) {
      return(opt_search(s, w, t, score.fun, comp.fun, min.len))
    } else {
      return(opt_search(w, t, e, score.fun, comp.fun, min.len))
    }
  }
}


