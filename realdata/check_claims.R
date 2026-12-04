root <- file.path(Sys.getenv("DGGM_ROOT", "."), "realdata")
load(file.path(root,"gbm_clean.RData")); rd <- file.path(root,"results")
f <- list(R=readRDS(file.path(rd,"fit_RegGMM.rds")), T=readRDS(file.path(rd,"fit_TwoStep.rds")))
f <- lapply(f, function(x){ x$B <- lapply(x$B, function(M){M[abs(M)<1e-8]<-0;M}); x})
ut <- upper.tri(diag(73)); cat("age sd:", sd(Z[,"age"]), " mean:", mean(Z[,"age"]), "\n")
r <- f$R$B[[1]][ut]; t <- f$T$B[[1]][ut]; sh <- r!=0 & t!=0
cat("shared", sum(sh), " same sign", sum(sign(r[sh])==sign(t[sh])), " T only", sum(t!=0 & r==0), " R only", sum(r!=0 & t==0), "\n")
pc <- function(x){K<-x$B[[1]]; d<-exp(x$Gamma[,1]); (-K/sqrt(outer(d,d)))[ut]}
pt <- abs(pc(f$T)); cat("|pcor| TwoStep shared: median", median(pt[sh]), " T-only: median", median(pt[t!=0 & r==0]), " max pcor", max(pt), "\n")
ce <- function(x) unlist(lapply(2:121, function(h) which(x$B[[h]][ut]!=0) + 1e5*h))
a <- ce(f$R); b <- ce(f$T); cat("cov-specific edges R", length(a), " T", length(b), " R in T", sum(a %in% b), "\n")
