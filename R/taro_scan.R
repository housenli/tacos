#' Tail-robust CovScan for a single change point
#' @param X design matrix of dimension n times p
#' @param y response vector of length n
#' @param trunc.fct Location-independent truncation factor. Use \code{Inf}
#'   for no truncation or \code{NA} to select the factor by Lepskii's rule.
#'   At split \code{k} in the window \code{(st, ed]}, the clipping cap is
#'   \code{trunc.fct * ((k - st) * (ed - k) / (ed - st))^(1 / (1 + eps))}.
#' @param eps (1+eps)-moment condition for both design and additive noise
#'            (default eps = 1)
#' @param detect.thd Fixed detection threshold (default 0). Detection requires
#'   a score strictly above the threshold. Use NA for permutation calibration
#'   at significance level alpha.
#' @param scan.type TaRo.McScan, TaRo.QcScan, or the sparsity-adaptive TaRo.Scan
#' @param search.type \code{"dyadic"} (default) searches a dyadic grid and refines
#'   the location with pairwise comparisons. \code{"full"} scans all admissible
#'   locations and returns the grid maximizer.
#' @param alpha significance level of test (default 0.1), only used when
#'              detect.thd = NA
#' @param num.perm number of permutation (default 100), only used when
#'                 detect.thd = NA
#' @param X.copy,y.copy Optional independent design/response copy for TaRo.Scan,
#'   with the same dimensions as X and y. If omitted, TaRo.QcScan uses the odd
#'   observations as its first sample and the even observations as its second;
#'   TaRo.QcScan alone omits the last observation when the input length is odd.
#'   TaRo.McScan always uses all rows of X.
#' @param backend Computation backend: `"auto"` (default) uses Rcpp when the
#'   package DLL is loaded, otherwise R; `"R"` retains the reference code and
#'   `"Rcpp"` requires the compiled backend. Both use the same R permutation
#'   RNG stream. The compiled backend caches Lepskii grid statistics;
#'   localization and permutation calibration rules are unchanged.
#' @details Without explicit copies, TaRo.Scan applies TaRo.McScan to all input
#'   observations. TaRo.QcScan uses odd/even halves on its native half-sample grid;
#'   its profile is interpolated to the full-sample grid by nearest neighbour
#'   in relative index, choosing the left neighbour at a tie. For detect.thd
#'   = NA, the full product rows are jointly permuted and then split again,
#'   repeating truncation selection and interpolation in every permutation.
#'   With explicit independent copies, TaRo.McScan uses X/y and TaRo.QcScan uses both
#'   copies on the same index grid, with independent permutations of the copies.
#'   TaRo.Scan uses minP calibration: each component score is converted to its
#'   inclusive upper-tail rank among the original and all permuted scores.
#'   The smaller component p-value is calibrated against the corresponding
#'   permutation minima using ranks.
#'   With permutation calibration, if both components reject, Section 4.3
#'   selects the component with the smaller marginal p-value, favoring
#'   TaRo.McScan on ties.
#'   Fixed detection thresholds may be a scalar or a named TaRo.McScan/TaRo.QcScan
#'   pair. If both components exceed their fixed thresholds, the squared
#'   normalized refined Mc score is divided by the normalized refined Qc score.
#'   Mc is selected if
#'   this ratio exceeds one, and Qc otherwise. The Section 4.1 normalizers use
#'   unit multiplying constants, the sample design covariance (pooled across
#'   explicit copies), and each component's native refined location and sample
#'   size. The common response-scale factors cancel. For zero design covariance,
#'   the design-scale ratio is set to one. A zero refined Qc score with a
#'   positive Mc score is treated as a positive infinite ratio.
#' @return A list containing the detection decision, location (n if no change),
#'   truncation factor (\code{truncation.level}) and, for permutation calibration,
#'   a p-value. TaRo.Scan
#'   additionally returns component results, raw-score thresholds, marginal
#'   p-values and ranks, and the observed/permuted minP scores (smaller is more
#'   significant). joint.threshold is the common strict marginal p-value cutoff. Its top-level score and
#'   truncation factor refer to the selected component; if neither rejects,
#'   truncation.level contains both component factors. With implicit splitting,
#'   returned TaRo.QcScan locations are mapped to the original input indices (the
#'   nearest full-sample index of the within-half location). Explicit copies
#'   retain their own index scale. The component sample sizes and interpolation
#'   grid/index mapping are also returned.
#'
taro_scan_1cp <- function(X, y, trunc.fct = Inf, eps = 1, detect.thd = 0,
                      scan.type = c("TaRo.McScan", "TaRo.QcScan", "TaRo.Scan"),
                      search.type = c("dyadic", "full"),
                      alpha = 0.1, num.perm = 100,
                      X.copy = NULL, y.copy = NULL,
                      backend = c("auto", "R", "Rcpp")) {
  backend <- match.arg(backend)
  if (exists(".scan_backend", mode = "function")) backend <- .scan_backend(backend) else {
    if (backend == "Rcpp") stop("Load the compiled tacos package to use Rcpp.")
    backend <- "R"
  }
  ret <- list()
  exists.cp <- TRUE
  n <- nrow(X)
  p <- ncol(X)
  if (n != length(y)) {
    stop("Row number of 'X' should equal to length of 'y'!")
  }
  ret$sample.size <- n
  ret$"dimension" <- p
  scan.type <- match.arg(scan.type)
  search.type <- match.arg(search.type)
  if (scan.type == "TaRo.Scan") {
    return(.taro_scan_joint(X, y, trunc.fct, eps, detect.thd,
                            search.type, alpha, num.perm,
                            X.copy, y.copy, backend))
  }
  if (!is.null(X.copy) || !is.null(y.copy)) {
    stop("X.copy and y.copy are only used with scan.type = 'TaRo.Scan'.")
  }
  ret$scan.type <- scan.type
  ret$search.type <- search.type
  st <- 0
  ed <- n
  Xy <- sweep(X, 1, y, '*')

  # set the grid
  if (search.type == "dyadic") {
    # dyadic grid
    rho <- 1/2
    grid <- rho^(0:floor(log(n/2)/log(1/rho)))*n/2
    grid <- unique(sort(c(floor(grid), ceiling(n-grid))))
  } else {
    bnd = max(round(2*log(ncol(X)*log(nrow(X)))), 0)
    grid  = (st + bnd + 1):(ed - bnd)
  }
  grid <- grid[grid >= st + 2 & grid <= ed - 2]
  er <- effect_rank(X)
  ggs <- .grid_search(Xy, st, ed, grid, trunc.fct, eps, scan.type, er, backend=backend)
  ret$detection.threshold <- detect.thd
  if (is.na(detect.thd)) { # determine threshold adaptively via permutation
    if (length(num.perm)!=1L || !is.finite(num.perm) || num.perm<1 || num.perm!=floor(num.perm))
      stop("num.perm must be a positive integer.")
    if (backend == "Rcpp") {
      stat.vec <- as.vector(.scan_permutation_scores(Xy,grid,trunc.fct,eps,er,
                                                    scan.type,num.perm))
    } else {
      stat.vec <- numeric(num.perm)
      ind.window <- (st+1):ed
      for (b in 1:num.perm) {
        Xyb = Xy
        Xyb[ind.window[sample.int(ed-st)], ] = Xyb[ind.window, ]
        ggsb <- .grid_search(Xyb, st, ed, grid, trunc.fct, eps, scan.type, er)
        stat.vec[b] <- ggsb$score
      }
    }
    pval <- (sum(stat.vec >= ggs$score) + 1)/(num.perm + 1)
    ret$p.value <- pval
    if (pval > alpha) {
      exists.cp <- FALSE
    }
  } else if (ggs$score <= detect.thd) {
    exists.cp <- FALSE
  }
  trunc.fct <- ggs$truncation.level
  kstar <- ggs$location
  score.fun <- ggs$score.function
  ret$truncation.level <- trunc.fct
  ret$exists.change <- exists.cp
  if (exists.cp == FALSE) {
    ret$estimated.change <- ed
    return(ret)
  }
  ret$initial.estimated.change <- kstar

  if (search.type == "dyadic") {
    # dyadic search
    if (kstar <= n/2) {
      a <- floor(kstar/2)
      b <- ceiling(2*kstar)
    } else {
      a <- floor(kstar-(n-kstar))
      b <- ceiling(kstar+(n-kstar)/2)
    }

    if (scan.type == "TaRo.McScan") {
      phi <- numeric(ncol(X))
      fct <- ((kstar - st)*(ed - kstar)/(kstar - st))^(1/(1+eps))
      stat <- tmcs_stat(Xy, kstar, st = st, ed = ed, trunc.cap = trunc.fct*fct, eps = eps,
                        output = "stat")
      id <- which.max(abs(stat))
      phi[id] = sign(stat[id])
      comp.fun <- function(ta, tb) {
        fct <- abs(ta-tb)
        return(sum(phi * (tmcs_stat(Xy, ta, st = st, ed = ed, trunc.cap = trunc.fct*fct,
                                    eps = eps, output = "stat") -
                            tmcs_stat(Xy, tb, st = st, ed = ed, trunc.cap = trunc.fct*fct,
                                      eps = eps, output = "stat"))))
      }
    } else if (scan.type == "TaRo.QcScan") {
      fct <- ((kstar - st)*(ed - kstar)/(kstar - st))^(1/(1+eps))
      phi <- tqcs_stat(Xy, kstar, st = st, ed = ed, trunc.cap = fct*trunc.fct,
                       eps = eps, output = "project")
      comp.fun <- function(ta, tb) {
        fct <- abs(ta-tb)
        return(sum(phi * (tqcs_stat(Xy, ta, st = st, ed = ed, trunc.cap = trunc.fct*fct,
                                    eps = eps, output = "stat") -
                            tqcs_stat(Xy, tb, st = st, ed = ed, trunc.cap = trunc.fct*fct,
                                      eps = eps, output = "stat"))))
      }
    }
    # optimistic search
    ecp <- opt_search(a, kstar, b, score.fun, comp.fun)
  } else {
    ecp <- kstar
  }
  ret$estimated.change <- ecp
  ret$score <- score.fun(ecp)
  return(ret)
}

#' Internal function for sparse grid search
#' @noRd
.grid_search_R <- function(Xy, st, ed, grid, trunc.fct, eps, scan.type,
                                   effect.rank, Xy.copy = NULL) {
  n <- nrow(Xy)
  p <- ncol(Xy)
  qc.stat <- function(...) {
    if (is.null(Xy.copy)) tqcs_stat(...) else
      .tqcs_stat_copy(..., Xy.copy = Xy.copy)
  }
  if (scan.type == "TaRo.McScan") {
    if (is.na(trunc.fct)) { # Lepskii method
      data.scale <- abs(Xy)
      theta.max <- max(data.scale)
      positive <- data.scale[data.scale > 0]
      if (!length(positive)) {
        # An identically zero product sample has no truncation to select.
        theta.max <- 1
        positive <- 1
      }
      theta.min <- min(positive)/(n/4)^(1/(1+eps))
      m.max <- ceiling(log2(theta.max/theta.min))
      cnst <- 1
      mhat <- 0
      for (m in 0:m.max) {
        theta.m <- theta.max*2^(-m)
        is.update <- TRUE
        for (r in 0:m) {
          theta.r <- theta.max*2^(-r)
          lepskii <- function(k) {
            fct <- ((k - st)*(ed - k)/(ed - st))^(1/(1+eps))
            return(max(abs(tmcs_stat(Xy, k, st = st, ed = ed, trunc.cap = theta.r*fct,
                                     eps = eps, output = "stat") -
                             tmcs_stat(Xy, k, st = st, ed = ed, trunc.cap = theta.m*fct,
                                       eps = eps, output = "stat"))))
          }
          if (max(sapply(grid, lepskii)) > cnst*theta.r*log(p*log(n))) {
            is.update <- FALSE
            break
          }
        }
        if (is.update) {
          mhat <- m
        }
      }
      trunc.fct <- theta.max*2^(-mhat)
    }
    score.fun <- function(k) {
      fct <- ((k - st)*(ed - k)/(ed - st))^(1/(1+eps))
      return(tmcs_stat(Xy, k, st = st, ed = ed, trunc.cap = fct*trunc.fct, eps = eps))
    }
  } else if (scan.type == "TaRo.QcScan") {
    if (is.na(trunc.fct)) { # Lepskii method
      data.scale <- sqrt(rowSums(Xy^2))
      if (!is.null(Xy.copy)) {
        data.scale <- c(data.scale, sqrt(rowSums(Xy.copy^2)))
      }
      theta.max <- max(data.scale)
      positive <- data.scale[data.scale > 0]
      if (!length(positive)) {
        theta.max <- 1
        positive <- 1
      }
      theta.min <- min(positive)/(n/4)^(1/(1+eps))
      m.max <- ceiling(log2(theta.max/theta.min))
      Cnst <- 1/sqrt(2)   # Constant 1/sqrt(2) in the paper
      cnst <- 1/sqrt(8) # Constant 1/(2*sqrt(2)) in the paper
      mhat <- 0
      for (m in 0:m.max) {
        theta.m <- theta.max*2^(-m)
        is.update <- TRUE
        for (r in 0:m) {
          theta.r <- theta.max*2^(-r)
          a.r <- theta.r*effect.rank^((1-eps)/4)*log(max(log(n), exp(1)))
          lepskii <- function(k) {
            fct <- ((k - st)*(ed - k)/(ed - st))^(1/(1+eps))
            T.r <- qc.stat(Xy, k, st = st, ed = ed, trunc.cap = theta.r*fct,
                             eps = eps)
            T.m <- qc.stat(Xy, k, st = st, ed = ed, trunc.cap = theta.m*fct,
                             eps = eps)
            return(abs(T.r - T.m)/(Cnst*a.r + cnst*sqrt(max(T.r, 0))))
          }
          if (max(sapply(grid, lepskii)) > Cnst*a.r) { # previously cnst*a.r
            is.update <- FALSE
            break
          }
        }
        if (is.update) {
          mhat <- m
        }
      }
      trunc.fct <- theta.max*2^(-mhat)
    }
    score.fun <- function(k) {
      fct <- ((k - st)*(ed - k)/(ed - st))^(1/(1+eps))
      return(qc.stat(Xy, k, st = st, ed = ed, trunc.cap = fct*trunc.fct, eps = eps))
    }
  }
  loc <- grid[which.max(sapply(grid, score.fun))]
  src <- score.fun(loc)
  return(list("location" = loc,
              "score" = src,
              "truncation.level" = trunc.fct,
              "score.function" = score.fun))
}

# Standalone source compatibility. Installed packages use scan_backend.R.
if (!exists(".scan_backend", mode = "function")) {
  .grid_search <- function(Xy, st, ed, grid, trunc.fct, eps, scan.type,
                          effect.rank, Xy.copy = NULL, backend = "R") {
    .grid_search_R(Xy,st,ed,grid,trunc.fct,eps,scan.type,effect.rank,Xy.copy)
  }
}

#' TaRo.QcScan statistic for two explicit independent samples
#' @noRd
.tqcs_stat_copy <- function(Xy, k, st = 0, ed = nrow(Xy), trunc.cap = Inf,
                            eps = 1, output = "score", Xy.copy) {
  # Unlike tqcs_stat(), the inputs have already been split; k is on the
  # common within-sample index scale, and no further odd/even split is used.
  first <- function(Z) {
    M <- row_norm_trunc(Z, trunc.cap)
    fct <- ((k-st)*(ed-k)/(ed-st))^(eps/(1+eps))
    fct * (colMeans(M[(k+1):ed, , drop = FALSE]) -
             colMeans(M[(st+1):k, , drop = FALSE]))
  }
  if (output == "project") return(first(Xy))
  if (output == "stat") return(first(Xy.copy))
  return(sum(first(Xy)*first(Xy.copy)))
}

#' Localisation for a jointly calibrated component
#' @noRd
.taro_localize <- function(ggs, Xy, Xy.copy, eps, method, search.type) {
  n <- nrow(Xy)
  kstar <- ggs$location
  theta <- ggs$truncation.level
  score.fun <- ggs$score.function
  if (search.type == "full") return(kstar)
  # The tipping application also uses this helper with a rho-adic grid.
  if (search.type == "rho-adic-comp") {
    a <- max(0, kstar - max(2, floor(min(kstar, n-kstar)/4)))
    b <- min(n, kstar + max(2, ceiling(min(kstar, n-kstar)/4)))
  } else if (kstar <= n/2) {
    a <- floor(kstar/2)
    b <- ceiling(2*kstar)
  } else {
    a <- floor(2*kstar-n)
    b <- ceiling(kstar+(n-kstar)/2)
  }
  fct <- (kstar*(n-kstar)/n)^(1/(1+eps))
  if (method == "TaRo.McScan") {
    stat <- tmcs_stat(Xy, kstar, trunc.cap=theta*fct, eps=eps, output="stat")
    phi <- numeric(ncol(Xy))
    id <- which.max(abs(stat))
    phi[id] <- sign(stat[id])
    stat.fun <- function(k, cap) tmcs_stat(Xy, k, trunc.cap=cap, eps=eps,
                                          output="stat")
  } else {
    phi <- .tqcs_stat_copy(Xy, kstar, trunc.cap=theta*fct, eps=eps,
                           output="project", Xy.copy=Xy.copy)
    stat.fun <- function(k, cap) .tqcs_stat_copy(Xy, k, trunc.cap=cap, eps=eps,
                                               output="stat", Xy.copy=Xy.copy)
  }
  comp.fun <- function(ta, tb) {
    cap <- theta*abs(ta-tb)^(1/(1+eps))
    return(sum(phi*(stat.fun(ta, cap)-stat.fun(tb, cap))))
  }
  return(opt_search(a, kstar, b, score.fun, comp.fun))
}

#' Sparsity-adaptive TaRo.Scan with joint permutation calibration
#' @noRd
.taro_scan_joint <- function(X, y, trunc.fct, eps, detect.thd, search.type,
                              alpha, num.perm, X.copy, y.copy, backend = "R") {
  n.input <- nrow(X)
  p <- ncol(X)
  valid.sample <- function(A, b) {
    is.matrix(A) && is.numeric(A) && is.numeric(b) &&
      nrow(A)==length(b) && ncol(A)>0 && all(is.finite(A)) && all(is.finite(b))
  }
  if (!valid.sample(X, y)) stop("X and y must be a finite numeric matrix/vector pair.")
  if (length(eps)!=1L || !is.finite(eps) || eps<=0 || eps>1)
    stop("eps must be in (0, 1].")
  if (length(trunc.fct)!=1L || (!is.na(trunc.fct) && trunc.fct<=0))
    stop("trunc.fct must be positive or NA for Lepskii selection.")
  split <- is.null(X.copy) && is.null(y.copy)
  if (split) {
    m <- floor(n.input/2)
    if (m<4L) stop("TaRo.Scan needs at least eight observations for odd/even splitting.")
    odd <- seq.int(1L, 2L*m, by=2L)
    even <- odd+1L
  } else if (!valid.sample(X.copy, y.copy) || !identical(dim(X.copy),dim(X))) {
    stop("Supply both X.copy and y.copy with the same dimensions as X and y.")
  }
  n <- nrow(X)
  if (!split) m <- n
  if (n<4L) stop("TaRo.Scan needs at least four observations in each sample.")
  methods <- c("TaRo.McScan", "TaRo.QcScan")
  calibrate <- length(detect.thd)==1L && is.na(detect.thd)
  if (calibrate) {
    if (length(alpha)!=1L || !is.finite(alpha) || alpha<=0 || alpha>=1)
      stop("alpha must be strictly between zero and one.")
    if (length(num.perm)!=1L || !is.finite(num.perm) ||
        num.perm<1 || num.perm!=floor(num.perm))
      stop("num.perm must be a positive integer.")
  } else {
    if (!is.numeric(detect.thd) || !length(detect.thd) %in% c(1L,2L) ||
        anyNA(detect.thd) || any(detect.thd<0))
      stop("detect.thd must be NA, a nonnegative scalar or a TaRo.McScan/TaRo.QcScan pair.")
    if (length(detect.thd)==2L && !is.null(names(detect.thd))) {
      if (!setequal(names(detect.thd),methods)) stop("Threshold names must be TaRo.McScan and TaRo.QcScan.")
      detect.thd <- detect.thd[methods]
    }
    thresholds <- setNames(rep(detect.thd,length.out=2L),methods)
  }
  grid <- .taro_probe_grid(n,p,search.type)
  qc.grid <- if(split) .taro_probe_grid(m,p,search.type) else grid
  nn <- .taro_nearest_grid(grid/n,qc.grid/m)
  qc.used <- sort(unique(qc.grid[nn]))
  Xy <- sweep(X,1,y,"*")
  Xy.copy <- if(split) NULL else sweep(X.copy,1,y.copy,"*")
  if (any(!is.finite(Xy)) || any(!is.finite(Xy.copy)))
    stop("Design-response products must be finite; rescale the inputs.")
  design.cov <- stats::cov(if (split) X else rbind(X, X.copy))
  cov.norm <- norm(design.cov, "2")
  er <- sum(diag(design.cov)) / cov.norm
  if (!is.finite(er) || er<=0) er <- 1
  evaluate <- function(A,B=NULL) {
    mc <- .grid_search(A,0,n,grid,trunc.fct,eps,"TaRo.McScan",er,backend=backend)
    qa <- if(split) A[odd,,drop=FALSE] else A
    qb <- if(split) A[even,,drop=FALSE] else B
    native <- .grid_search(qa,0,m,qc.used,trunc.fct,eps,"TaRo.QcScan",er,Xy.copy=qb,backend=backend)
    # Use one numerical path for observed and permuted scores: recomputing an
    # R profile after a compiled scan can perturb exact permutation ties.
    profile <- if (backend == "Rcpp") native$profile[match(qc.grid[nn],qc.used)] else
      vapply(qc.grid[nn],native$score.function,numeric(1))
    best <- which.max(profile)
    qc <- list(location=grid[best],score=profile[best],profile=profile,
                truncation.level=native$truncation.level,native=native,
                score.function=function(k) {
                  j <- .taro_nearest_grid(k/n,qc.grid/m)
                  native$score.function(qc.grid[j])
                })
    list(TaRo.McScan=mc,TaRo.QcScan=qc)
  }
  observed <- evaluate(Xy,Xy.copy)
  scores <- vapply(observed,`[[`,numeric(1),"score")
  ret <- list(sample.size=n.input, dimension=p, scan.type="TaRo.Scan",
              search.type=search.type, component.sample.size=c(TaRo.McScan=n,TaRo.QcScan=m),
              sample.split=split, omitted.observations=0L,
              quadratic.omitted.observations=if(split) n-2L*m else 0L,
              grid=grid,quadratic.grid=qc.grid,quadratic.nearest.index=nn,
              component.scan.scores=scores)
  if (calibrate) {
    perm <- matrix(NA_real_,num.perm,2L,dimnames=list(NULL,methods))
    if (backend == "Rcpp") {
      perm[,] <- .scan_permutation_scores(Xy,grid,trunc.fct,eps,er,"TaRo.Scan",
                                          num.perm,Xy.copy,qc.used)
    } else for (b in seq_len(num.perm)) {
      # Without explicit copies, permute ALL product rows, then split for Qc.
      # The inverse assignment matches the original standalone TaRo.McScan API.
      if(split) {
        A <- Xy; A[sample.int(n), ] <- Xy
      } else A <- Xy[sample.int(n),,drop=FALSE]
      B <- if(split) NULL else Xy.copy[sample.int(n), , drop=FALSE]
      perm[b, ] <- vapply(evaluate(A,B),`[[`,numeric(1),"score")
    }
    calibration <- .taro_minp_calibration(rbind(scores,perm),alpha)
    thresholds <- calibration$thresholds
    ret$p.value <- calibration$p.value
    ret$calibration.method <- "minP"
    ret$component.p.values <- calibration$component.p.values
    ret$component.ranks <- calibration$component.ranks
    ret$permutation.scores <- perm
    ret$joint.score <- unname(calibration$min.p.values[1])
    ret$permutation.joint.scores <- calibration$min.p.values[-1]
    ret$joint.threshold <- calibration$p.cutoff
    ret$joint.rank.cutoff <- calibration$rank.cutoff
  }
  ret$detection.threshold <- thresholds
  # Integer ranks make the strict cutoff exact, including ties and negative scores.
  detected <- if(calibrate) calibration$detected else scores>thresholds
  components <- lapply(methods,function(method) {
    ggs <- observed[[method]]
    z <- list(exists.change=unname(detected[method]),
               detection.threshold=unname(thresholds[method]),
               truncation.level=ggs$truncation.level,
               scan.score=ggs$score, estimated.change=n.input)
    if (detected[method]) {
      if(method=="TaRo.QcScan") {
        qa <- if(split) Xy[odd,,drop=FALSE] else Xy
        qb <- if(split) Xy[even,,drop=FALSE] else Xy.copy
        k <- .taro_localize(ggs$native,qa,qb,eps,method,search.type)
        z$estimated.change <- as.integer(round(k*n/m))
        z$score <- ggs$native$score.function(k)
      } else {
        k <- .taro_localize(ggs,Xy,NULL,eps,method,search.type)
        z$estimated.change <- k
        z$score <- ggs$score.function(k)
      }
      z$initial.estimated.change <- ggs$location
    }
    return(z)
  })
  names(components) <- methods
  ret$component.results <- components
  ret$exists.change <- any(detected)
  ret$truncation.level <- vapply(observed,`[[`,numeric(1),"truncation.level")
  if (!ret$exists.change) {
    ret$estimated.change <- n.input
    return(ret)
  }
  if (sum(detected)==1L) {
    selected <- methods[detected]
  } else if (calibrate) {
    selected <- methods[which.min(ret$component.p.values)]
  } else {
    mc <- components$TaRo.McScan
    qc <- components$TaRo.QcScan
    # Recover the within-sample index from the rounded full-sample location.
    qc.k <- round(qc$estimated.change * (m / n))
    log.location.scale <- function(k, size) {
      (log(min(k, size - k)) - log(log(p * log(size)))) / (1 + eps)
    }
    # Section 4.1: log(zeta_Qc / zeta_Mc^2), with unit constants.
    # The common omega and Psi factors cancel, and sigma_X^2 is the largest variance.
    log.design.ratio <- if (cov.norm > 0) log(cov.norm) - log(max(diag(design.cov))) else 0
    log.scale.ratio <- log.design.ratio + (3 - eps) * eps / (2 + 2 * eps) * log(er) +
      log.location.scale(qc.k, m) - 2 * log.location.scale(mc$estimated.change, n)
    choose.mc <- mc$score > 0 && qc$score >= 0 &&
      2 * log(mc$score) - log(qc$score) + log.scale.ratio > 0
    selected <- if (choose.mc) "TaRo.McScan" else "TaRo.QcScan"
  }
  ret$selected.scan <- selected
  for (name in c("initial.estimated.change","estimated.change","truncation.level","score"))
    ret[[name]] <- components[[selected]][[name]]
  return(ret)
}

#' Symmetric minP calibration of observed and permuted component scores
#' @noRd
.taro_minp_calibration <- function(scores,alpha) {
  scores <- as.matrix(scores)
  if(!is.numeric(scores) || nrow(scores)<2L || ncol(scores)!=2L ||
      any(!is.finite(scores))) stop("Need finite observed/permuted TaRo.McScan and TaRo.QcScan scores.")
  if(length(alpha)!=1L || !is.finite(alpha) || alpha<=0 || alpha>=1)
    stop("alpha must be strictly between zero and one.")
  colnames(scores) <- c("TaRo.McScan","TaRo.QcScan")
  N <- nrow(scores)
  ranks <- apply(scores,2,function(v) as.integer(rank(-v,ties.method="max")))
  minima <- apply(ranks,1,min)
  # Count attainable p-values rather than multiply alpha*N, avoiding rounding
  # at a nominal level that is exactly on the discrete p-value grid.
  allowed <- sum(seq_len(N)/N<=alpha)
  cutoff <- if(allowed>0L) sort(minima[-1])[allowed] else 0L
  thresholds <- if(cutoff>0L) apply(scores,2,function(v) sort(v,decreasing=TRUE)[cutoff]) else
    setNames(rep(Inf,2L),colnames(scores))
  detected <- ranks[1,]<cutoff
  pvalue <- mean(minima<=minima[1])
  stopifnot(any(detected)==(pvalue<=alpha),all(detected==(scores[1,]>thresholds)))
  list(p.value=pvalue,component.p.values=ranks[1,]/N,component.ranks=ranks,
       min.p.values=minima/N,rank.cutoff=cutoff,p.cutoff=cutoff/N,
       thresholds=thresholds,detected=detected)
}

#' Candidate grids on each sample's own index scale
#' @noRd
.taro_probe_grid <- function(n,p,search.type) {
  if(search.type=="full") {
    bnd <- max(round(2*log(p*log(n))),0)
    grid <- seq_len(n-1L)
    grid <- grid[grid>bnd & grid<=n-bnd]
  } else {
    # The joint null simulation also uses the rho-adic grid.
    rho <- if(search.type=="rho-adic") 5/6 else 1/2
    grid <- rho^(0:floor(log(n/2)/log(1/rho)))*n/2
    grid <- unique(sort(c(floor(grid),ceiling(n-grid))))
  }
  grid <- grid[grid>=2 & grid<=n-2]
  if(!length(grid))stop("No valid search locations; increase sample size or change search.type.")
  grid
}

#' Deterministic nearest-neighbour mapping in relative sample index
#' @noRd
.taro_nearest_grid <- function(target,reference) {
  stopifnot(length(reference)>0,all(diff(reference)>0))
  vapply(target,function(t) {
    distance <- abs(reference-t)
    # Resolve mathematical midpoint ties to the left, despite rounding.
    tolerance <- 16*.Machine$double.eps*max(1,abs(t))
    which(distance<=min(distance)+tolerance)[1]
  },integer(1))
}


