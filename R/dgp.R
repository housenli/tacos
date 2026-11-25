#' Data generation with Gaussian designs and Gaussian additive errors
#' @param n sample size
#' @param p dimension
#' @param cps a vector of change points
#' @param ss a scalar (same for all change points) or a vector of individual
#'           sparsity levels for each change point
#' @param snrs a scalar (same for all change points) or a vector of individual
#'           SNR levels for each change point
#' @param Cov.Mat design covariance matrix of dimension p times p
#' @param noise.level standard deviation of additive noise
#'
data_teeth_gauss <- function(n, p, cps = round(n/4), ss = round(p/10),
                           snrs = c(2), Cov.Mat = diag(p), noise.level = 1) {
  X <- mvtnorm::rmvnorm(n, rep(0, p), Cov.Mat)
  cps <- unique(sort(round(cps)))
  cps <- cps[cps > 0 & cps < n]
  ncp <- length(cps)
  if (length(ss) == 1) { ss <- rep(ss, ncp) }
  if (length(ss) != ncp) {
    stop(paste0("The length of 'ss' should be either 1 or equal to ",
                "the number of distinct values in 'cps'!"))
  }
  if (length(snrs) == 1) { snrs <- rep(snrs, ncp) }
  if (length(snrs) != ncp) {
    stop(paste0("The length of 'snrs' should be either 1 or equal to ",
                "the number of distinct values in 'cps'!"))
  }

  Delta <- matrix(0, nrow = p, ncol = ncp)
  for (i in 1:ncp) {
    s <- ss[i]
    rho <- snrs[i]
    # generate random indices to change;
    # entries 1 to s of a random permutation of (1 .. p)
    idx <- sample.int(p)[1:s]

    Delta[idx, i] <- stats::rnorm(s)
    Delta[idx, i] <- rho * Delta[idx, i] / sqrt(sum(Delta[idx, i]^2))
  }

  brks <- c(0, cps, n)
  Beta <- matrix(0, nrow = p, ncol = ncp+1)
  mu <- matrix(0, nrow = p, ncol = 1) # starting baseline
  Beta[, 1] = mu - Delta[,1]/2
  for (i in 1:ncp) {
    Beta[,i+1] = Beta[,i] + Delta[,i]
  }
  Y = matrix(0, nrow = n, ncol = 1)
  for (i in 1:(ncp+1)) {
    seg <- (brks[i]+1):brks[i+1]
    Y[seg] <- X[seg, ] %*% Beta[,i] + stats::rnorm(length(seg), sd = noise.level)
  }
  return(list(Y = Y, X = X, cps = cps, Beta = Beta))
}

#' Data generation with t-distributed designs and t-distributed additive errors
#' @param n sample size
#' @param p dimension
#' @param cps a vector of change points
#' @param ss a scalar (same for all change points) or a vector of individual
#'           sparsity levels for each change point
#' @param snrs a scalar (same for all change points) or a vector of individual
#'           SNR levels for each change point
#' @param Cov.Mat design covariance matrix of dimension p times p
#' @param df.design degree of freedom for the design
#' @param noise.level standard deviation of additive noise
#' @param df.noise degree of freedom for the additive noise
#'
data_teeth_t <- function(n, p, cps = round(n/4), ss = round(p/10),
                         snrs = c(2), Cov.Mat = diag(p), df.design = 3,
                         noise.level = 1, df.noise = 1.5) {
  if (df.design > 2) {
    Scl.Mat <- Cov.Mat*(1-2/df.design)
  } else {
    Scl.Mat <- Cov.Mat
  }
  X <- mvtnorm::rmvt(n, sigma = Scl.Mat, df = df.design)
  cps <- unique(sort(round(cps)))
  cps <- cps[cps > 0 & cps < n]
  ncp <- length(cps)
  if (length(ss) == 1) { ss <- rep(ss, ncp) }
  if (length(ss) != ncp) {
    stop(paste0("The length of 'ss' should be either 1 or equal to ",
                "the number of distinct values in 'cps'!"))
  }
  if (length(snrs) == 1) { snrs <- rep(snrs, ncp) }
  if (length(snrs) != ncp) {
    stop(paste0("The length of 'snrs' should be either 1 or equal to ",
                "the number of distinct values in 'cps'!"))
  }

  Delta <- matrix(0, nrow = p, ncol = ncp)
  for (i in 1:ncp) {
    s <- ss[i]
    rho <- snrs[i]
    # generate random indices to change;
    # entries 1 to s of a random permutation of (1 .. p)
    idx <- sample.int(p)[1:s]

    Delta[idx, i] <- stats::rnorm(s)
    Delta[idx, i] <- rho * Delta[idx, i] / sqrt(sum(Delta[idx, i]^2))
  }

  brks <- c(0, cps, n)
  Beta <- matrix(0, nrow = p, ncol = ncp+1)
  mu <- matrix(0, nrow = p, ncol = 1) # starting baseline
  Beta[, 1] = mu - Delta[,1]/2
  for (i in 1:ncp) {
    Beta[,i+1] = Beta[,i] + Delta[,i]
  }
  Y = matrix(0, nrow = n, ncol = 1)
  for (i in 1:(ncp+1)) {
    seg <- (brks[i]+1):brks[i+1]
    Y[seg] <- X[seg, ] %*% Beta[,i] +
      stats::rt(length(seg), df = df.noise)/stats::qt(.75, df = df.noise)*noise.level
  }
  return(list(Y = Y, X = X, cps = cps, Beta = Beta))
}
