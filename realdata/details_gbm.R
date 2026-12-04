root <- file.path(Sys.getenv("DGGM_ROOT", "."), "realdata")
load(file.path(root,"gbm_clean.RData")); rd <- file.path(root,"results")
f <- list(R=readRDS(file.path(rd,"fit_RegGMM.rds")), T=readRDS(file.path(rd,"fit_TwoStep.rds")))
f <- lapply(f, function(x){ x$B <- lapply(x$B, function(M){M[abs(M)<1e-8]<-0;M}); x$Gamma[,-1][abs(x$Gamma[,-1])<1e-8]<-0; x})
g <- colnames(Y_resid); cv <- c("pop",colnames(Z)); p <- 73; ut <- upper.tri(diag(p))
cat("genes:", paste(g, collapse=" "), "\n")
for (m in names(f)) { d <- rowSums(f[[m]]$B[[1]]!=0); cat(m,"degree summary:", summary(d), "\n top hubs:", paste(names(sort(setNames(d,g),dec=TRUE))[1:10], sort(d,dec=TRUE)[1:10], collapse=", "), "\n")
  cat(" isolated:", paste(g[d==0], collapse=" "), "\n")
  b0 <- f[[m]]$B[[1]][ut]; cat(" B0 sign: neg(pos pcor)", sum(b0<0), " pos", sum(b0>0), "\n")}
for (s in c("rs434256","rs6701524","rs10509346","rs1347069","rs10519201","rs306098","rs2053158","age")) {
  h <- match(s, cv); cat("\n==", s, "carriers", if (s %in% colnames(Z)[1:118]) sum(Z[,s]) else NA, "\n")
  for (m in names(f)) { M <- f[[m]]$B[[h]]; idx <- which(ut & M!=0, arr.ind=TRUE)
    cat(" ", m, ":", paste(sprintf("%s-%s(%+.2f)", g[idx[,1]], g[idx[,2]], M[idx]), collapse=", "), "\n") } }
cat("\nage diag:\n"); a <- f$T$Gamma[, match("age",cv)]; print(round(sort(setNames(a,g)[a!=0]),3))
cat("gender diag:", sum(f$T$Gamma[,match("gender",cv)]!=0), " gender edges T/R:", sum(f$T$B[[match("gender",cv)]][ut]!=0), sum(f$R$B[[match("gender",cv)]][ut]!=0), "\n")
cat("diag intercept range T:", round(range(f$T$Gamma[,1]),2), " R:", round(range(f$R$Gamma[,1]),2), "\n")
cat("lambda T:", round(summary(f$T$lambda),4), " lambda R:", round(summary(f$R$lambda),4), "\n")
cat("nonconverged nodes:", g[!f$T$converged], "\n")
# carriers of network-modifying covariates
for (m in names(f)) { ne <- sapply(f[[m]]$B[-1], function(M) sum(M[ut]!=0)); car <- c(colSums(Z[,1:118]),NA,NA)
  cat(m, "SNP modifiers by carriers: <10:", sum(ne[1:118]>0 & car[1:118]<10), " 10-29:", sum(ne[1:118]>0 & car[1:118]>=10 & car[1:118]<30), " >=30:", sum(ne[1:118]>0 & car[1:118]>=30), " edges from <10-carrier SNPs:", sum(ne[1:118][car[1:118]<10]), "of", sum(ne), "\n") }
cat("SNPs total by carriers <10:", sum(colSums(Z[,1:118])<10), " 10-29:", sum(colSums(Z[,1:118])>=10 & colSums(Z[,1:118])<30), " >=30:", sum(colSums(Z[,1:118])>=30), "\n")
# diag effects by carriers
dc <- colSums(f$T$Gamma[,2:119]!=0); cat("diag SNPs: n", sum(dc>0), " median carriers", median(colSums(Z[,1:118])[dc>0]), " min", min(colSums(Z[,1:118])[dc>0]), "\n")
