## =====================================================================
## Compare the main GBM fits (q = 120) with the rare-variant sensitivity
## fits (q = 108; the 12 SNPs with < 10 carriers removed).
##
## Input : gbm_clean.RData, results/fit_RegGMM.rds, fit_TwoStep.rds,
##         results/sens_q108/fit_RegGMM_q108.rds, fit_TwoStep_q108.rds
## Output: results/sens_q108/
##   sensitivity_summary.txt   plain-text numbers
##   sensitivity_metrics.csv   long-format metrics
##   tab_sensitivity.tex       LaTeX table for the real-data section
##   fig_sensitivity.pdf       B_0 and per-SNP stability plots
##
## Usage (from any folder): Rscript compare_sensitivity_q108.R
## =====================================================================
root <- Sys.getenv("DGGM_ROOT", ".")
rd   <- file.path(root, "realdata", "results")
sd   <- file.path(rd, "sens_q108")
load(file.path(root, "realdata", "gbm_clean.RData"))

fits <- list(
  RegGMM  = list(old = readRDS(file.path(rd, "fit_RegGMM.rds")),
                 new = readRDS(file.path(sd, "fit_RegGMM_q108.rds"))),
  TwoStep = list(old = readRDS(file.path(rd, "fit_TwoStep.rds")),
                 new = readRDS(file.path(sd, "fit_TwoStep_q108.rds"))))

## zero solver round-off so the selection counts are not inflated
clean <- function(f, tol = 1e-8) {
  f$B <- lapply(f$B, function(M) { M[abs(M) < tol] <- 0; M })
  f$Gamma[abs(f$Gamma) < tol] <- 0
  f
}
fits <- lapply(fits, lapply, clean)

genes <- fits$RegGMM$old$genes
p <- length(genes); ut <- upper.tri(diag(p)); npair <- sum(ut)
carriers <- colSums(Z[, 1:118])
rare <- names(carriers)[carriers < 10]
common <- setdiff(colnames(Z), rare)
common_snps <- common[common %in% colnames(Z)[1:118]]   # 106 SNPs (age, gender are not SNPs)
paper_snps <- c("rs6701524", "rs10509346", "rs10519201", "rs1347069", "rs503314", "rs306098")

## selection helpers -------------------------------------------------------
edge_mat <- function(f, covs) {
  M <- vapply(covs, function(cv) f$B[[match(cv, c("population", f$covariates))]][ut] != 0,
              logical(npair))
  colnames(M) <- covs; M
}
diag_vec <- function(f, cv) {
  f$Gamma[, match(cv, f$covariates) + 1] != 0
}
B0 <- function(f) f$B[[1]]
partial_cor <- function(f) {
  B0m <- B0(f); d <- exp(f$Gamma[, 1])
  P <- -B0m / sqrt(outer(d, d)); diag(P) <- 0; P
}

## per-method stability ----------------------------------------------------
res <- list()
for (m in names(fits)) {
  fo <- fits[[m]]$old; fn <- fits[[m]]$new
  old_common <- edge_mat(fo, common_snps); new_common <- edge_mat(fn, common_snps)
  eo <- B0(fo)[ut] != 0; en <- B0(fn)[ut] != 0
  sh <- eo & en
  po <- partial_cor(fo)[ut]; pn <- partial_cor(fn)[ut]
  deg_o <- rowSums(B0(fo) != 0); deg_n <- rowSums(B0(fn) != 0)
  hub <- function(d) genes[order(-d)][1:5]
  age_eo <- edge_mat(fo, "age")[, 1]; age_en <- edge_mat(fn, "age")[, 1]
  n_snp_o <- colSums(old_common); n_snp_n <- colSums(new_common)
  res[[m]] <- list(
    e0_old = sum(eo), e0_new = sum(en), e0_shared = sum(sh),
    e0_jacc = sum(sh) / sum(eo | en),
    e0_ret_old = sum(sh) / sum(eo), e0_ret_new = sum(sh) / sum(en),
    e0_sign = if (sum(sh)) sum(sign(B0(fo)[ut][sh]) == sign(B0(fn)[ut][sh])) else 0,
    b0_cor = if (sum(sh) > 2) cor(po[sh], pn[sh]) else NA_real_,
    deg_cor = cor(deg_o, deg_n), deg_mean_abs = mean(abs(deg_o - deg_n)),
    iso_old = sum(deg_o == 0), iso_new = sum(deg_n == 0),
    hub_old = hub(deg_o), hub_new = hub(deg_n),
    hub_overlap = length(intersect(hub(deg_o), hub(deg_n))),
    cov_edges_old = sum(old_common), cov_edges_new = sum(new_common),
    cov_shared = sum(old_common & new_common),
    cov_jacc = sum(old_common & new_common) / sum(old_common | new_common),
    cov_ret_old = sum(old_common & new_common) / sum(old_common),
    snp_mod_old = sum(n_snp_o > 0), snp_mod_new = sum(n_snp_n > 0),
    snp_mod_shared = sum(n_snp_o > 0 & n_snp_n > 0),
    snp_count_cor = cor(n_snp_o, n_snp_n),
    age_edges_old = sum(age_eo), age_edges_new = sum(age_en),
    age_edges_shared = sum(age_eo & age_en),
    diag_cov_old = sum(colSums(fo$Gamma[, -1] != 0) > 0),
    diag_cov_new = sum(colSums(fn$Gamma[, -1] != 0) > 0),
    diag_gene_old = sum(rowSums(fo$Gamma[, -1] != 0) > 0),
    diag_gene_new = sum(rowSums(fn$Gamma[, -1] != 0) > 0),
    gamma_age_old = fo$Gamma[, match("age", fo$covariates) + 1],
    gamma_age_new = fn$Gamma[, match("age", fn$covariates) + 1],
    time_old = fo$time_sec / 60, time_new = fn$time_sec / 60,
    conv_old = if (!is.null(fo$converged)) sum(fo$converged) else NA,
    conv_new = if (!is.null(fn$converged)) sum(fn$converged) else NA,
    iter_new = if (!is.null(fn$n_iter)) range(fn$n_iter) else NA)
  a <- res[[m]]
  a$age_diag_old <- sum(diag_vec(fo, "age")); a$age_diag_new <- sum(diag_vec(fn, "age"))
  a$age_diag_shared <- sum(diag_vec(fo, "age") & diag_vec(fn, "age"))
  a$age_diag_sign <- sum(sign(a$gamma_age_old) == sign(a$gamma_age_new) & a$gamma_age_new != 0)
  a$gamma_age_cor <- if (stats::sd(a$gamma_age_old) > 0 && stats::sd(a$gamma_age_new) > 0)
    cor(a$gamma_age_old, a$gamma_age_new) else NA_real_
  a$gamma_age_maxdiff <- max(abs(a$gamma_age_old - a$gamma_age_new))
  res[[m]] <- a
}

## old contributions of the SNPs that are dropped --------------------------
dropped <- lapply(fits, function(x) {
  e <- vapply(rare, function(cv) sum(x$old$B[[match(cv, c("population", x$old$covariates))]][ut] != 0),
              numeric(1))
  d <- vapply(rare, function(cv) sum(x$old$Gamma[, match(cv, x$old$covariates) + 1] != 0), numeric(1))
  data.frame(snp = rare, carriers = carriers[rare], edges = as.integer(e), diag = as.integer(d))
})
names(dropped$RegGMM)[3:4] <- c("edges_RegGMM", "diag_RegGMM")
names(dropped$TwoStep)[3:4] <- c("edges_TwoStep", "diag_TwoStep")

## numbers for the text ----------------------------------------------------
fmt <- function(x, d = 1) sprintf(paste0("%.", d, "f"), x)
L <- c("Rare-variant sensitivity analysis: 12 SNPs with < 10 carriers removed (q = 108)",
       sprintf("Dropped SNPs: %s", paste(sprintf("%s (%d)", rare, carriers[rare]), collapse = ", ")),
       sprintf("Kim & Zhang (2026) SNPs dropped: %s",
               paste(intersect(paper_snps, rare), collapse = ", ")),
       sprintf("Kim & Zhang (2026) SNPs retained: %s",
               paste(intersect(paper_snps, common), collapse = ", ")),
       sprintf("Mean model: residuals of the q = 108 fit are identical to the main fit (max abs diff %.1e)",
               max(abs(Y_resid - readRDS(file.path(sd, "data_q108.rds"))$y))),
       "")
for (m in names(res)) {
  a <- res[[m]]
  L <- c(L, sprintf("===== %s =====", m),
         sprintf("B_0: %d -> %d edges; shared %d (%.0f%% of q=120, %.0f%% of q=108); Jaccard %.2f; same sign %d/%d; cor of partial correlations %.3f",
                 a$e0_old, a$e0_new, a$e0_shared, 100 * a$e0_ret_old, 100 * a$e0_ret_new,
                 a$e0_jacc, a$e0_sign, a$e0_shared, a$b0_cor),
         sprintf("B_0 degree: correlation %.3f, mean |change| %.2f; isolated genes %d -> %d; top-5 hubs overlap %d/5",
                 a$deg_cor, a$deg_mean_abs, a$iso_old, a$iso_new, a$hub_overlap),
         sprintf("Top hubs q=120: %s; q=108: %s",
                 paste(a$hub_old, collapse = ", "), paste(a$hub_new, collapse = ", ")),
         sprintf("Covariate-specific edges on the 106 common SNPs: %d -> %d; shared %d (%.0f%% of q=120); Jaccard %.2f",
                 a$cov_edges_old, a$cov_edges_new, a$cov_shared, 100 * a$cov_ret_old, a$cov_jacc),
         sprintf("SNPs modifying the network: %d -> %d; %d in both; cor of per-SNP edge counts %.3f",
                 a$snp_mod_old, a$snp_mod_new, a$snp_mod_shared, a$snp_count_cor),
         sprintf("Age: %d -> %d edges; %d shared", a$age_edges_old, a$age_edges_new, a$age_edges_shared),
         sprintf("Diagonal: %d -> %d covariates; %d -> %d genes; age %d -> %d genes (%d shared, %d same sign); cor(gamma_age) %.3f, max |diff| %.3f",
                 a$diag_cov_old, a$diag_cov_new, a$diag_gene_old, a$diag_gene_new,
                 a$age_diag_old, a$age_diag_new, a$age_diag_shared, a$age_diag_sign,
                 a$gamma_age_cor, a$gamma_age_maxdiff),
         sprintf("Convergence: %s", if (is.na(a$conv_old)) "not applicable (RegGMM)" else sprintf("%d/%d -> %d/%d nodes", a$conv_old, p, a$conv_new, p)),
         "")
}
L <- c(L, "Old contributions of the 12 dropped SNPs (q = 120 fit):",
       capture.output(print(cbind(dropped$RegGMM,
                                  dropped$TwoStep[, c("edges_TwoStep", "diag_TwoStep")]), row.names = FALSE)), "")
writeLines(L, file.path(sd, "sensitivity_summary.txt"))
cat(paste(L, collapse = "\n"))

## long-format metrics -----------------------------------------------------
rows <- list()
add <- function(m, metric, old, new) rows[[length(rows) + 1]] <<-
  data.frame(method = m, metric = metric, q120 = old, q108 = new)
for (m in names(res)) {
  a <- res[[m]]
  add(m, "edges_B0", a$e0_old, a$e0_new)
  add(m, "edges_B0_shared", a$e0_shared, a$e0_shared)
  add(m, "edges_B0_jaccard", a$e0_jacc, a$e0_jacc)
  add(m, "B0_partial_cor_shared", a$b0_cor, a$b0_cor)
  add(m, "B0_degree_cor", a$deg_cor, a$deg_cor)
  add(m, "isolated_genes", a$iso_old, a$iso_new)
  add(m, "cov_edges_common_snps", a$cov_edges_old, a$cov_edges_new)
  add(m, "cov_edges_shared", a$cov_shared, a$cov_shared)
  add(m, "cov_edges_jaccard", a$cov_jacc, a$cov_jacc)
  add(m, "snps_modifying_network", a$snp_mod_old, a$snp_mod_new)
  add(m, "snps_modifying_shared", a$snp_mod_shared, a$snp_mod_shared)
  add(m, "age_edges", a$age_edges_old, a$age_edges_new)
  add(m, "age_edges_shared", a$age_edges_shared, a$age_edges_shared)
  add(m, "diag_covariates", a$diag_cov_old, a$diag_cov_new)
  add(m, "diag_genes", a$diag_gene_old, a$diag_gene_new)
  add(m, "age_diag_genes", a$age_diag_old, a$age_diag_new)
  add(m, "gamma_age_cor", a$gamma_age_cor, a$gamma_age_cor)
  add(m, "converged_nodes", a$conv_old, a$conv_new)
}
M <- do.call(rbind, rows)
utils::write.csv(M, file.path(sd, "sensitivity_metrics.csv"), row.names = FALSE)

## LaTeX table -------------------------------------------------------------
r <- res
tab <- c("\\begin{table}[ht]", "\\centering", "\\footnotesize",
  "\\caption{Rare-variant sensitivity analysis: the 12 SNPs with fewer than 10 carriers are removed ($q=108$) and the whole pipeline is rerun. Rows with ``common SNPs'' use the same 106 SNPs in both fits, so the 34 (RegGMM) and 94 (TwoStep) edges attached to the dropped SNPs are excluded from both columns.}",
  "\\label{tab:rd_rare}", "\\begin{tabular}{lrrrr}", "\\toprule",
  " & \\multicolumn{2}{c}{RegGMM} & \\multicolumn{2}{c}{TwoStep} \\\\",
  "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}",
  " & $q=120$ & $q=108$ & $q=120$ & $q=108$ \\\\", "\\midrule",
  sprintf("Edges in $\\hat B_0$ & %d & %d & %d & %d \\\\",
          r$RegGMM$e0_old, r$RegGMM$e0_new, r$TwoStep$e0_old, r$TwoStep$e0_new),
  sprintf("Shared with the $q=120$ fit & \\multicolumn{2}{c}{%d (%.0f\\%%)} & \\multicolumn{2}{c}{%d (%.0f\\%%)} \\\\",
          r$RegGMM$e0_shared, 100 * r$RegGMM$e0_ret_old,
          r$TwoStep$e0_shared, 100 * r$TwoStep$e0_ret_old),
  sprintf("Jaccard similarity of $\\hat B_0$ & \\multicolumn{2}{c}{%.2f} & \\multicolumn{2}{c}{%.2f} \\\\",
          r$RegGMM$e0_jacc, r$TwoStep$e0_jacc),
  sprintf("Isolated genes in $\\hat B_0$ & %d & %d & %d & %d \\\\",
          r$RegGMM$iso_old, r$RegGMM$iso_new, r$TwoStep$iso_old, r$TwoStep$iso_new),
  sprintf("Covariate-specific edges, common SNPs & %d & %d & %d & %d \\\\",
          r$RegGMM$cov_edges_old, r$RegGMM$cov_edges_new,
          r$TwoStep$cov_edges_old, r$TwoStep$cov_edges_new),
  sprintf("~~shared with the $q=120$ fit & \\multicolumn{2}{c}{%d (%.0f\\%%)} & \\multicolumn{2}{c}{%d (%.0f\\%%)} \\\\",
          r$RegGMM$cov_shared, 100 * r$RegGMM$cov_ret_old,
          r$TwoStep$cov_shared, 100 * r$TwoStep$cov_ret_old),
  sprintf("Common SNPs modifying the network & %d & %d & %d & %d \\\\",
          r$RegGMM$snp_mod_old, r$RegGMM$snp_mod_new,
          r$TwoStep$snp_mod_old, r$TwoStep$snp_mod_new),
  sprintf("Age: edges modified & %d & %d & %d & %d \\\\",
          r$RegGMM$age_edges_old, r$RegGMM$age_edges_new,
          r$TwoStep$age_edges_old, r$TwoStep$age_edges_new),
  sprintf("Age: genes with a diagonal effect & -- & -- & %d & %d \\\\",
          r$TwoStep$age_diag_old, r$TwoStep$age_diag_new),
  sprintf("Covariates with a diagonal effect & -- & -- & %d & %d \\\\",
          r$TwoStep$diag_cov_old, r$TwoStep$diag_cov_new),
  "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(tab, file.path(sd, "tab_sensitivity.tex"))

## figure ------------------------------------------------------------------
grDevices::pdf(file.path(sd, "fig_sensitivity.pdf"), width = 10, height = 4)
op <- par(mfrow = c(1, 3), mar = c(4.2, 4.2, 2.5, 1))
for (m in names(fits)) {
  po <- partial_cor(fits[[m]]$old)[ut]; pn <- partial_cor(fits[[m]]$new)[ut]
  plot(po, pn, pch = 19, cex = 0.35, col = "#0072B260",
       xlab = "partial correlation, q = 120", ylab = "partial correlation, q = 108",
       main = sprintf("%s: B0 (r = %.3f)", m, cor(po, pn)))
  abline(0, 1, lty = 2, col = "grey40")
}
co <- edge_mat(fits$TwoStep$old, common_snps); cn <- edge_mat(fits$TwoStep$new, common_snps)
plot(colSums(co), colSums(cn), pch = 19, cex = 0.7, col = "#D55E00",
     xlab = "edges modified, q = 120", ylab = "edges modified, q = 108",
     main = "TwoStep: per-SNP edges (common SNPs)")
abline(0, 1, lty = 2, col = "grey40")
ix <- union(which(colSums(co) >= 10), which(colSums(cn) >= 10))
graphics::text(colSums(co)[ix], colSums(cn)[ix], common_snps[ix], pos = 3, cex = 0.6)
par(op); grDevices::dev.off()

cat("\nWritten:", paste(c("sensitivity_summary.txt", "sensitivity_metrics.csv",
                          "tab_sensitivity.tex", "fig_sensitivity.pdf"), collapse = ", "), "\n")
