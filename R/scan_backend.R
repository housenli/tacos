# Internal dispatch; sourcing the R files without loading the DLL retains the
# original pure-R implementation. Explicit Rcpp requests never silently fall back.
.scan_backend <- function(backend) {
  backend <- match.arg(backend, c("auto", "R", "Rcpp"))
  available <- exists(".scan_grid_cpp", mode = "function") &&
    is.loaded("_tacos_scan_grid_cpp", PACKAGE = "tacos") &&
    exists("_tacos_scan_grid_cpp", envir = environment(.scan_grid_cpp),
           inherits = TRUE)
  if (backend == "auto") return(if (available) "Rcpp" else "R")
  if (backend == "Rcpp" && !available)
    stop("The Rcpp scan backend is unavailable. Install and load the compiled tacos package.")
  backend
}

.grid_search <- function(Xy, st, ed, grid, trunc.lvl, eps, scan.type,
                         effect.rank, Xy.copy = NULL, backend = "R") {
  if (backend == "R")
    return(.grid_search_R(Xy, st, ed, grid, trunc.lvl, eps, scan.type,
                         effect.rank, Xy.copy))
  ans <- .scan_grid_cpp(Xy, as.integer(grid), st, ed, trunc.lvl, eps,
                        effect.rank, scan.type == "TaRo.QcScan", Xy.copy)
  theta <- ans$truncation.level
  # Localization deliberately shares the reference implementation. Its handful
  # of evaluations is cheap, and this preserves all existing search semantics.
  ans$score.function <- function(k) {
    cap <- theta * ((k-st)*(ed-k)/(ed-st))^(1/(1+eps))
    if (scan.type == "TaRo.McScan") tmcs_stat(Xy,k,st,ed,cap,eps) else
      if (is.null(Xy.copy)) tqcs_stat(Xy,k,st,ed,cap,eps) else
        .tqcs_stat_copy(Xy,k,st,ed,cap,eps,Xy.copy=Xy.copy)
  }
  ans
}

.scan_permutation_scores <- function(Xy, grid, trunc.lvl, eps, er, scan.type,
                                     num.perm, Xy.copy = NULL, qc.grid = NULL) {
  n <- nrow(Xy)
  orders <- matrix(0L,n,num.perm)
  copies <- !is.null(Xy.copy)
  copy.orders <- if (copies) matrix(0L,n,num.perm) else NULL
  for (b in seq_len(num.perm)) {
    if (copies) {
      orders[,b] <- sample.int(n)
      copy.orders[,b] <- sample.int(n)
    } else orders[sample.int(n),b] <- seq_len(n)
  }
  .scan_permutations_cpp(Xy, as.integer(grid), trunc.lvl, eps, er, scan.type,
                         orders, Xy.copy, copy.orders, as.integer(qc.grid))
}
