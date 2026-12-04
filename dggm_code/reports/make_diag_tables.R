## Diagonal-selection metrics (TwoStep Gamma vs truth, h >= 1) from server_results fits.
## Run from a folder containing the extracted sim12_n*_results / sim14_n*_results; U = project root.
U <- Sys.getenv("DGGM_ROOT", ".")
tg <- function(pool){ p<-nrow(pool$nu); q<-ncol(pool$X); qe<-length(pool$pms)
  G<-matrix(0,p,q+1); di<-if(is.null(pool$diag_idx)) seq_len(qe-1) else pool$diag_idx
  G[,c(1,di+1)]<-pool$nu; G }
out <- list()
for (s in c("12","14")) {
  G0 <- tg(readRDS(sprintf("%s/dggm_code/data/sim%s_pool.rds",U,s)))
  act <- G0[,-1]!=0; Sact <- colSums(act)>0
  cat("study",s,": true diag entries",sum(act)," active covs",which(Sact),"\n")
  for (n in c(500,1000,2000,3000)) {
    fs <- list.files(sprintf("sim%s_n%d_results",s,n), pattern="^n.*_r[0-9]+\\.rds$", full.names=TRUE)
    for (f in fs) { x <- readRDS(f); sel <- x$twostep$Gamma[,-1]!=0; Ssel <- colSums(sel)>0
      TP<-sum(sel&act); FP<-sum(sel&!act)
      out[[length(out)+1]] <- data.frame(study=s,n=n,r=x$r,TP=TP,FP=FP,
        TPR=TP/sum(act), FPR=FP/sum(!act), prec=if(TP+FP>0) TP/(TP+FP) else NA,
        TPRd=mean(Ssel[Sact]), FPRd=mean(Ssel[!Sact])) }
  }
}
d <- do.call(rbind,out); write.csv(d,"diag_metrics.csv",row.names=FALSE)
ag <- aggregate(cbind(TPR,FPR,prec,TPRd,FPRd)~study+n, d, function(v) c(m=mean(v),se=sd(v)/sqrt(length(v))))
print(do.call(data.frame,ag), digits=4); print(table(d$study,d$n))
# check vs metrics.csv TPR_G
for (s in c("12","14")) { m<-read.csv(sprintf("%s/report%s_100/metrics.csv",U,s)); m<-m[m$method=="TwoStep-DGGM",]
  mm<-merge(m,d[d$study==s,],by=c("n","r")); cat(s,"max|TPR_G diff|",max(abs(mm$TPR_G-mm$TPR)),"max|FPR_G diff|",max(abs(mm$FPR_G-mm$FPR)),"\n")
  cat("Lasso/RegGMM TPR_G range:", range(read.csv(sprintf("%s/report%s_100/metrics.csv",U,s))$TPR_G[m0<-read.csv(sprintf("%s/report%s_100/metrics.csv",U,s))$method!="TwoStep-DGGM"]),"\n") }

## ---- LaTeX tables ----
U <- Sys.getenv("DGGM_ROOT", ".")
d<-read.csv("diag_metrics.csv")
ms<-function(v,dig) sprintf(paste0("%.",dig,"f (%.",dig,"f)"),mean(v),sd(v)/sqrt(length(v)))
z<-function(dig) sprintf(paste0("%.",dig,"f (%.",dig,"f)"),0,0)
ns<-c(500,1000,2000,3000); meth<-c("Lasso","RegGMM","TwoStep")
## Table: diagonal coefficient selection
L<-c("\\begin{table}[htbp]","\\centering","\\footnotesize",
"\\caption{Selection performance for the diagonal coefficients $[B_h]_{jj}$, $h=1,\\ldots,q$, based on 100 replicates. Lasso and RegGMM hold the diagonal fixed and select no diagonal effects, so their precision is undefined (--). Bold marks the best value in each column. Standard errors are listed in parentheses.}",
"\\label{tab:sim_diagsel}","\\resizebox{\\textwidth}{!}{%","\\begin{tabular}{llcccccc}","\\toprule",
" & & \\multicolumn{3}{c}{Scenario 1} & \\multicolumn{3}{c}{Scenario 2} \\\\","\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}",
"$n$ & Method & TPR & FPR & Precision & TPR & FPR & Precision \\\\","\\midrule")
for(n in ns){ for(m in meth){
  cells<-unlist(lapply(c(12,14),function(s){ x<-d[d$study==s&d$n==n,]
    if(m=="TwoStep") c(paste0("\\textbf{",ms(x$TPR,3),"}"),ms(x$FPR,3),paste0("\\textbf{",ms(x$prec,3),"}")) else c(z(3),z(3),"--")}))
  L<-c(L,paste0(if(m=="Lasso") sprintf("\\multirow{3}{*}{%d}",n) else "", " & ",m," & ",paste(cells,collapse=" & ")," \\\\")) }
  L<-c(L,if(n<3000) "\\midrule" else "\\bottomrule")}
L<-c(L,"\\end{tabular}}","\\vspace{4pt}","\\begin{minipage}{0.92\\textwidth}","\\footnotesize",
"The FPR column is not marked: Lasso and RegGMM attain $\\mathrm{FPR}=0$ only because they set every diagonal effect to zero.","\\end{minipage}","\\end{table}")
writeLines(L,"tab_diagsel.tex")
## covsel diag cells: 12 rows x (S1,S2), each "TPRd & FPRd"
cc<-c(); for(n in ns) for(m in meth) for(s in c(12,14)){ x<-d[d$study==s&d$n==n,]
  cc<-c(cc, if(m=="TwoStep") paste0(ms(x$TPRd,2)," & ",ms(x$FPRd,3)) else paste0(z(2)," & ",z(3))) }
writeLines(cc,"covsel_cells.txt")
## BLR table
a<-read.csv(file.path(U,"report12_100/metrics.csv")); b<-read.csv(file.path(U,"report14_100/metrics.csv"))
a$fpd<-a$FP_cov6_10; b$fpd<-b$FP_g3; mm<-c(Lasso="Lasso",RegGMM="RegGMM",TwoStep="TwoStep-DGGM")
L<-c("\\begin{table}[htbp]","\\centering","\\footnotesize",
"\\caption{Blurred diagonal-effect rate $\\mathrm{BLR}_{\\mathrm{diag}}$ ($\\times10^{-3}$) based on 100 replicates, where $N_{\\mathcal{D}}=6125$ in both scenarios. Bold marks the smallest value in each column. Standard errors are listed in parentheses.}",
"\\label{tab:sim_blr}","\\begin{tabular}{llcc}","\\toprule","$n$ & Method & Scenario 1 & Scenario 2 \\\\","\\midrule")
for(n in ns){ for(m in meth){ v<-sapply(list(a,b),function(D) ms(1000*D$fpd[D$n==n&D$method==mm[m]]/6125,2))
  if(m=="TwoStep") v<-paste0("\\textbf{",v,"}")
  L<-c(L,paste0(if(m=="Lasso") sprintf("\\multirow{3}{*}{%d}",n) else ""," & ",m," & ",paste(v,collapse=" & ")," \\\\"))}
  L<-c(L,if(n<3000) "\\midrule" else "\\bottomrule")}
L<-c(L,"\\end{tabular}","\\end{table}"); writeLines(L,"tab_blr.tex")
