# Installed-package equivalence test. Optional first argument is library path.
args <- commandArgs(TRUE)
if (length(args)) .libPaths(c(args[1], .libPaths()))
library(tacos)
near <- function(a,b) {
  delta <- all.equal(a,b,tolerance=1e-11,check.attributes=FALSE)
  if (!isTRUE(delta)) stop(paste(delta,collapse="; "))
}
ns <- asNamespace("tacos")
gridR <- get(".grid_search_R",ns)
gridC <- get(".grid_search",ns)
permC <- get(".scan_permutation_scores",ns)
probe <- get(".taro_probe_grid",ns)
checked <- 0L
# Both search modes, all truncation modes, component/joint scans, odd/even samples,
# heavy tails, sparse zeros, and explicit independent copies.
for (n in c(32L,33L)) for (theta in c(Inf,0.7,NA_real_)) {
  set.seed(500+n)
  X <- matrix(rt(n*4,3),n,4); X[seq(1,n,3),2] <- 0
  y <- rt(n,1.5) + 3*X[,1]*(seq_len(n)>n/2)
  D <- matrix(rnorm(n*4),n,4); v <- rnorm(n)
  for (search in c("dyadic","full")) {
    for (method in c("TaRo.McScan","TaRo.QcScan","TaRo.Scan","copies")) {
      opt <- list(X=X,y=y,trunc.fct=theta,eps=0.5,detect.thd=NA,
                  scan.type=if(method=="copies") "TaRo.Scan" else method,
                  search.type=search,alpha=0.2,num.perm=7L)
      if (method=="copies") {opt$X.copy<-D; opt$y.copy<-v}
      set.seed(891); a <- do.call(taro_scan_1cp,c(opt,list(backend="R"))); ra <- .Random.seed
      set.seed(891); b <- do.call(taro_scan_1cp,c(opt,list(backend="Rcpp"))); rb <- .Random.seed
      tryCatch(near(a,b),error=function(e) stop(paste(n,theta,search,method,conditionMessage(e))))
      stopifnot(identical(ra,rb),identical(a$p.value,b$p.value),
                identical(a$exists.change,b$exists.change),a$estimated.change==b$estimated.change)
      # Force localization too, even for low-power samples.
      opt$detect.thd <- 0
      a <- do.call(taro_scan_1cp,c(opt,list(backend="R")))
      b <- do.call(taro_scan_1cp,c(opt,list(backend="Rcpp")))
      tryCatch(near(a,b),error=function(e) stop(paste("fixed",n,theta,search,method,conditionMessage(e))))
      checked <- checked+1L
    }
  }
}
# Individual permutation scores, grid profiles and Lepskii factors, not only p-values.
for (eps in c(0.5,1)) for (method in c("TaRo.McScan","TaRo.QcScan")) {
  set.seed(211); Z<-matrix(rnorm(35*3),35,3); g<-probe(35,3,"dyadic")
  for (theta in c(Inf,0.4,NA_real_)) {
    a<-gridR(Z,0,35,g,theta,eps,method,2)
    b<-gridC(Z,0,35,g,theta,eps,method,2,backend="Rcpp")
    near(a$truncation.level,b$truncation.level); near(a$score,b$score)
    near(vapply(g,a$score.function,numeric(1)),b$profile)
    set.seed(19)
    ref<-vapply(seq_len(9),function(i) {
      z<-Z;z[sample.int(35),]<-Z
      gridR(z,0,35,g,theta,eps,method,2)$score
    },numeric(1)); ra<-.Random.seed
    set.seed(19); fast<-as.vector(permC(Z,g,theta,eps,2,method,9))
    near(ref,fast); stopifnot(identical(ra,.Random.seed))
  }
}
# Degenerate products and exact ties must not generate spurious detections.
set.seed(3); X<-matrix(rnorm(48*3),48,3)
for (y in list(rep(0,48),rep(1,48))) for (method in c("TaRo.McScan","TaRo.QcScan","TaRo.Scan")) {
  if(all(y==1)) X[,]<-1
  for(theta in c(Inf,0.4,NA_real_)) {
    # Constant design has undefined effective rank for standalone adaptive Qc.
    if(all(y==1) && method=="TaRo.QcScan" && is.na(theta)) next
    opt<-list(X=X,y=y,scan.type=method,trunc.fct=theta,detect.thd=NA,num.perm=9)
    set.seed(14); a<-do.call(taro_scan_1cp,c(opt,list(backend="R")))
    set.seed(14); b<-do.call(taro_scan_1cp,c(opt,list(backend="Rcpp")))
    tryCatch(near(a,b),error=function(e) stop(paste("ties",theta,method,all(y==0),conditionMessage(e))))
    stopifnot(a$p.value==1,!b$exists.change)
  }
}
# p=1, nonzero subwindows, explicit copies and epsilon=1.
Z<-matrix(seq(-4,5,length.out=32),32,1)
for(method in c("TaRo.McScan","TaRo.QcScan")) for(copy in list(NULL,-Z)) {
  a<-gridR(Z,4,28,c(8,12,20),NA,1,method,1,copy)
  b<-gridC(Z,4,28,c(8,12,20),NA,1,method,1,copy,backend="Rcpp")
  near(a$score,b$score);near(a$truncation.level,b$truncation.level)
}
set.seed(8); X<-matrix(rnorm(64),32,2);y<-rnorm(32)
set.seed(11);a<-taro_scan_1cp(X,y,detect.thd=NA,num.perm=9,backend="auto")
set.seed(11);b<-taro_scan_1cp(X,y,detect.thd=NA,num.perm=9,backend="Rcpp")
near(a,b)

# Check a rank override that changes quadratic truncation and its null scores.
set.seed(1)
design <- matrix(rt(40L * 5L, 3), 40L, 5L)
response <- rt(40L, 2) + 2 * design[,1] * (seq_len(40L) > 20L)
products <- design * response
grid <- probe(40L, 5L, "dyadic")
reference <- gridR(products, 0, 40L, grid, NA, 0.5, "TaRo.QcScan", 5)
stopifnot(reference$truncation.level !=
            gridR(products, 0, 40L, grid, NA, 0.5, "TaRo.QcScan", 1)$truncation.level)
set.seed(19)
null <- replicate(9L, {
  permuted <- products
  permuted[sample.int(40L), ] <- products
  gridR(permuted, 0, 40L, grid, NA, 0.5, "TaRo.QcScan", 5)$score
})
for (backend in c("R", "Rcpp")) {
  set.seed(19)
  fit <- taro_scan_1cp(design, response, eps = 0.5, scan.type = "TaRo.QcScan",
                      effect.rank = 5, detect.thd = NA, num.perm = 9L, backend = backend)
  near(fit$truncation.level, reference$truncation.level)
  near(fit$p.value, (1 + sum(null >= reference$score)) / 10)
}

# The supplied rank also enters the joint fixed-threshold component comparison.
set.seed(9)
design <- matrix(rt(40L * 5L, 3), 40L, 5L)
response <- rt(40L, 2) + 2 * design[,1] * (seq_len(40L) > 20L)
for (backend in c("R", "Rcpp")) {
  selected <- vapply(c(1, 5), function(rank) {
    taro_scan_1cp(design, response, trunc.fct = Inf, eps = 0.5, scan.type = "TaRo.Scan",
                  effect.rank = rank, backend = backend)$selected.scan
  }, character(1))
  stopifnot(identical(selected, c("TaRo.QcScan", "TaRo.McScan")))
}

# Sourcing all files must remain usable even when a package DLL is already loaded:
# generated Rcpp wrappers in a fresh environment have no native-symbol bindings.
if (file.exists("R/taro_scan.R")) {
  env <- new.env(parent=globalenv())
  for (f in list.files("R",pattern="[.]R$",full.names=TRUE)) sys.source(f,env)
  stopifnot(env$.scan_backend("auto")=="R")
  set.seed(11); near(env$taro_scan_1cp(X,y,detect.thd=NA,num.perm=9),
                     local({set.seed(11); taro_scan_1cp(X,y,detect.thd=NA,num.perm=9,backend="R")}))
}
cat("PASS:",checked,"scenario/search/truncation combinations; calibrated and fixed thresholds,\n",
    "individual permutation scores, RNG state, profiles, copies, ties and subwindows.\n")
