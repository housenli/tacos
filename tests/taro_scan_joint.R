# Check the installed R reference backend against independent calculations.
library(tacos)
taro_scan_1cp <- function(...) tacos::taro_scan_1cp(..., backend = "R")
.taro_probe_grid <- tacos:::.taro_probe_grid
.taro_nearest_grid <- tacos:::.taro_nearest_grid
.taro_minp_calibration <- tacos:::.taro_minp_calibration
near <- function(a,b) stopifnot(isTRUE(all.equal(a,b,tolerance=1e-11,check.attributes=FALSE)))
must.fail <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
set.seed(432)
n <- 48L; p <- 3L; eps <- .5; cap <- 2.5; B <- 19L
X <- matrix(rnorm(n*p),n,p)
W <- matrix(rnorm(n*p),n,p)
beta <- c(rep(0,20),rep(3,n-20))
y <- beta*X[,1]+rnorm(n)
v <- beta*W[,1]+rnorm(n)
A <- X*y; D <- W*v
rho <- 1/2
g <- rho^(0:floor(log(n/2)/log(1/rho)))*n/2
g <- unique(sort(c(floor(g),ceiling(n-g))))
g <- g[g>=2 & g<=n-2]

# Independent direct detector implementation for fixed truncation. In
# particular, TaRo.McScan must use ONLY the first sample; TaRo.QcScan uses their product.
direct <- function(A,D) {
  contrasts <- function(Z,k,radial) {
    t <- cap*(k*(n-k)/n)^(1/(1+eps))
    if (radial) {
      Z <- Z*pmin(1,t/pmax(sqrt(rowSums(Z^2)),.Machine$double.eps))
    } else Z <- sign(Z)*pmin(abs(Z),t)
    (k*(n-k)/n)^(eps/(1+eps))*
      (colMeans(Z[(k+1):n,,drop=FALSE])-colMeans(Z[1:k,,drop=FALSE]))
  }
  c(TaRo.McScan=max(vapply(g,function(k) max(abs(contrasts(A,k,FALSE))),numeric(1))),
    TaRo.QcScan=max(vapply(g,function(k) sum(contrasts(A,k,TRUE)*contrasts(D,k,TRUE)),numeric(1))))
}
set.seed(99)
observed <- direct(A,D)
permuted <- t(vapply(seq_len(B),function(b) {
  a <- A[sample.int(n),,drop=FALSE]
  d <- D[sample.int(n),,drop=FALSE]
  direct(a,d)
},numeric(2)))
ensemble <- rbind(observed,permuted)
ranks <- apply(ensemble,2,function(v) vapply(v,function(t) sum(v>=t),integer(1)))
minima <- apply(ranks,1,min)
pv <- mean(minima<=minima[1])
alpha <- .2
cutoff <- sort(minima[-1])[floor(alpha*nrow(ensemble))]
thresholds <- apply(ensemble,2,function(v) sort(v,decreasing=TRUE)[cutoff])
set.seed(99)
z <- taro_scan_1cp(X,y,scan.type="TaRo.Scan",X.copy=W,y.copy=v,
                    trunc.fct=cap,eps=eps,search.type="dyadic",detect.thd=NA,
                    num.perm=B,alpha=alpha)
near(z$component.scan.scores,observed)
near(z$permutation.scores,permuted)
near(z$component.ranks,ranks)
near(z$component.p.values,ranks[1,]/nrow(ensemble))
near(z$permutation.joint.scores,minima[-1]/nrow(ensemble))
near(z$joint.score,minima[1]/nrow(ensemble));near(z$p.value,pv)
near(z$detection.threshold,thresholds)
near(z$joint.threshold,cutoff/nrow(ensemble))
stopifnot(z$calibration.method=="minP",is.null(z$reference.scales))
stopifnot(z$exists.change==(pv<=alpha))

# Implicit splitting affects TaRo.QcScan only: TaRo.McScan must retain ALL tracts,
# its original full-sample grid, and its original permutation stream.
XX <- matrix(NA_real_,2*n,p); yy <- numeric(2*n)
XX[seq(1,2*n,2),] <- X; XX[seq(2,2*n,2),] <- W
yy[seq(1,2*n,2)] <- y; yy[seq(2,2*n,2)] <- v
for (search in c("dyadic","full")) {
  standalone <- taro_scan_1cp(XX,yy,scan.type="TaRo.McScan",search.type=search)
  both <- taro_scan_1cp(XX,yy,scan.type="TaRo.Scan",search.type=search)
  near(both$component.results$TaRo.McScan$initial.estimated.change,standalone$initial.estimated.change)
  near(both$grid,.taro_probe_grid(2*n,p,search))
  stopifnot(both$component.sample.size["TaRo.McScan"]==2*n,
            both$component.sample.size["TaRo.QcScan"]==n)
  near(both$quadratic.nearest.index,
       .taro_nearest_grid(both$grid/(2*n),both$quadratic.grid/n))
}
near(.taro_nearest_grid(c(.25,.5),c(0,.5,1)),c(1L,2L))
set.seed(123)
standalone <- taro_scan_1cp(XX,yy,scan.type="TaRo.McScan",detect.thd=NA,num.perm=19,alpha=.2)
set.seed(123)
both <- taro_scan_1cp(XX,yy,scan.type="TaRo.Scan",detect.thd=NA,num.perm=19,alpha=.2)
near(standalone$p.value,(1+sum(both$permutation.scores[,"TaRo.McScan"]>=
                              both$component.scan.scores["TaRo.McScan"]))/20)
odd.X<-rbind(XX,rep(1e6,p));odd.y<-c(yy,-1e6)
odd<-taro_scan_1cp(odd.X,odd.y,scan.type="TaRo.Scan")
stopifnot(odd$omitted.observations==0L,odd$quadratic.omitted.observations==1L,
          odd$component.sample.size["TaRo.McScan"]==2*n+1L)

# Fixed component thresholds: only Mc rejects, only Qc rejects, neither,
# and both-reject selection follows the squared-vs-linear comparison rule.
fit <- function(thresholds) taro_scan_1cp(X,y,scan.type="TaRo.Scan",X.copy=W,y.copy=v,
                        detect.thd=thresholds,search.type="full")
mc <- fit(c(TaRo.McScan=1e-8,TaRo.QcScan=Inf))
qc <- fit(c(TaRo.QcScan=1e-8,TaRo.McScan=Inf)) # named thresholds are reordered
no <- fit(Inf)
stopifnot(mc$selected.scan=="TaRo.McScan",qc$selected.scan=="TaRo.QcScan",
          !no$exists.change,no$estimated.change==n)
# Section 4.1 normalizers use refined locations and native sample sizes.
check.selection <- function(result, design, eps) {
  cs <- result$component.results
  stopifnot(all(vapply(cs, `[[`, logical(1), "exists.change")))
  sizes <- unname(result$component.sample.size)
  locations <- unname(vapply(cs, `[[`, numeric(1), "estimated.change"))
  locations[2] <- round(locations[2] * sizes[2] / sizes[1])
  location.scale <- (pmin(locations, sizes-locations) /
                       log(ncol(design) * log(sizes)))^(1/(1+eps))
  Sigma <- cov(design)
  lambda <- max(eigen(Sigma, symmetric=TRUE, only.values=TRUE)$values)
  rank <- sum(diag(Sigma))/lambda
  zeta.mc <- sqrt(max(diag(Sigma))) * location.scale[1]
  zeta.qc <- lambda * rank^((3-eps)*eps/(2+2*eps)) * location.scale[2]
  C <- (cs$TaRo.McScan$score/zeta.mc)^2/(cs$TaRo.QcScan$score/zeta.qc)
  selected <- if (C>1) "TaRo.McScan" else "TaRo.QcScan"
  stopifnot(result$selected.scan==selected,
            result$estimated.change==cs[[selected]]$estimated.change)
}
for (thresholds in list(0,c(.1,.1),c(.1,10),c(1,.01))) {
  check.selection(fit(thresholds),rbind(X,W),1)
}
check.selection(odd,odd.X,1)

# Exercise a case where the fixed-threshold ratio and the marginal
# permutation p-values favor different components.
set.seed(555)
design <- matrix(rnorm(55*4),55,4)
response <- rnorm(55)*.05 + 2*design[,1]*(seq_len(55)>21)
for (multiplier in c(.01,1)) for (threshold in c(0,NA)) {
  set.seed(44)
  fit.selection <- taro_scan_1cp(design,response,scan.type="TaRo.Scan",
                                 X.copy=design,y.copy=multiplier*response,eps=.6,
                                 trunc.fct=Inf,
                                 detect.thd=threshold,num.perm=19,alpha=.35)
  if (is.na(threshold)) {
    stopifnot(all(vapply(fit.selection$component.results, `[[`, logical(1), "exists.change")),
              fit.selection$component.p.values[["TaRo.QcScan"]] <
                fit.selection$component.p.values[["TaRo.McScan"]],
              fit.selection$selected.scan=="TaRo.QcScan",
              fit.selection$estimated.change==
                fit.selection$component.results$TaRo.QcScan$estimated.change)
  } else {
    check.selection(fit.selection,rbind(design,design),.6)
    stopifnot(fit.selection$selected.scan==
                if(multiplier==.01) "TaRo.McScan" else "TaRo.QcScan")
  }
}

# When both components reject with equal marginal p-values, use Qc.
design <- matrix(rep(c(-1,1),24),ncol=1)
response <- design[,1]*rep(c(0,1),each=24)
set.seed(42)
tied <- taro_scan_1cp(design,response,scan.type="TaRo.Scan",X.copy=design,
                      y.copy=response,detect.thd=NA,num.perm=19,alpha=.1)
stopifnot(all(vapply(tied$component.results, `[[`, logical(1), "exists.change")),
          length(unique(tied$component.p.values))==1L,
          tied$selected.scan=="TaRo.QcScan",
          tied$estimated.change==tied$component.results$TaRo.QcScan$estimated.change)

# All-zero ties: minP=1 and joint p=1; too few permutations forbid rejection.
zero <- taro_scan_1cp(matrix(0,32,2),rep(0,32),scan.type="TaRo.Scan",
                       trunc.fct=NA,detect.thd=NA,num.perm=3,alpha=.1)
stopifnot(zero$p.value==1,!zero$exists.change,zero$estimated.change==32,
          zero$joint.score==1,zero$joint.threshold==0,all(is.infinite(zero$detection.threshold)))

# Independently rerun adaptive truncation on each permuted pair.
Sigma <- cov(rbind(X, W))
rank <- sum(diag(Sigma)) / max(eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values)
grid_search <- tacos:::.grid_search_R
adaptive_scores <- function(first, second) {
  mc <- grid_search(first, 0, n, g, NA, 1, "TaRo.McScan", rank)
  qc <- grid_search(first, 0, n, g, NA, 1, "TaRo.QcScan", rank, Xy.copy = second)
  c(TaRo.McScan = mc$score, TaRo.QcScan = qc$score)
}
set.seed(51)
adaptive <- taro_scan_1cp(X,y,scan.type="TaRo.Scan",X.copy=W,y.copy=v,
                          search.type="dyadic",trunc.fct=NA,
                          detect.thd=NA,num.perm=3,alpha=.5)
near(adaptive$component.scan.scores, adaptive_scores(A, D))
stopifnot(all(is.finite(vapply(adaptive$component.results, `[[`, numeric(1), "truncation.level"))))
set.seed(51)
adaptive_permuted <- t(replicate(3L, {
  first <- A[sample.int(n), , drop = FALSE]
  second <- D[sample.int(n), , drop = FALSE]
  adaptive_scores(first, second)
}))
near(adaptive$permutation.scores, adaptive_permuted)

# Input contract and the original component API remain usable.
stopifnot(identical(eval(formals(tacos::taro_scan_1cp)$search.type), c("dyadic", "full")))
for (method in c("TaRo.McScan", "TaRo.QcScan", "TaRo.Scan")) {
  stopifnot(taro_scan_1cp(X,y,scan.type=method)$search.type == "dyadic")
  for (search in c("rho-adic", "rho-adic-comp", "dyadic-comp")) {
    must.fail(taro_scan_1cp(X,y,scan.type=method,search.type=search))
  }
}
must.fail(taro_scan_1cp(X,y,scan.type="TaRo.Scan",X.copy=W))
must.fail(taro_scan_1cp(X,y,scan.type="TaRo.Scan",detect.thd=NA,num.perm=0))
must.fail(taro_scan_1cp(X,y,scan.type="TaRo.Scan",detect.thd=c(NA,1)))
must.fail(taro_scan_1cp(X,y,scan.type="TaRo.Scan",detect.thd=NA,alpha=1))
for (method in c("TaRo.McScan","TaRo.QcScan")) {
  set.seed(45)
  component <- taro_scan_1cp(XX,yy,scan.type=method,trunc.fct=NA,
                             detect.thd=NA,num.perm=3,alpha=1,search.type="dyadic")
  stopifnot(component$exists.change,is.finite(component$estimated.change),
            component$p.value>=.25,component$p.value<=1)
}
cat("Passed minP rank/threshold reference, independent paired permutations, splitting,\n",
    "all searches, full-sample TaRo.McScan, nearest-neighbour interpolation, selection, ties and reselection.\n")

# Rank calibration: exact finite-ensemble size bound, arbitrary ties and negative
# Qc scores, monotone transformations, and zero/negative raw critical values.
set.seed(19)
for(N in c(2L,7L,20L))for(scores in list(matrix(rnorm(2*N),N,2),
    matrix(sample(-2:2,2*N,TRUE),N,2),matrix(-1,N,2))) {
  for(alpha in c(.01,.1,.2,.29,.5,.9)) {
    decisions<-vapply(seq_len(N),function(i) {
      ordered<-scores[c(i,setdiff(seq_len(N),i)),,drop=FALSE]
      ans<-.taro_minp_calibration(ordered,alpha)
      R<-apply(ordered,2,function(v) vapply(v,function(t)sum(v>=t),integer(1)))
      u<-apply(R,1,min)
      near(ans$p.value,mean(u<=u[1]))
      stopifnot(any(ans$detected)==(ans$p.value<=alpha),
        all(ans$detected==(ordered[1,]>ans$thresholds)))
      transformed<-cbind(exp(ordered[,1]),ordered[,2]^3)
      near(ans$p.value,.taro_minp_calibration(transformed,alpha)$p.value)
      ans$p.value<=alpha
    },logical(1))
    stopifnot(mean(decisions)<=alpha+1e-12)
  }
}
cat("Passed inclusive-rank minP calibration, threshold equivalence, ties, negative scores and finite-ensemble size bounds.\n")
