## =====================================================================
## Summaries of the GBM real data fits (RegGMM vs TwoStep)
## Input : realdata/results/fit_RegGMM.rds, fit_TwoStep.rds, realdata/gbm_clean.RData
## Output: realdata/results/
##   summary.txt                 overview printed below
##   edges_<method>.csv          all nonzero off-diagonal terms (gene1, gene2, term, value)
##   covariates_<method>.csv     per covariate: #edges it modifies, #diagonal effects, carriers
##   diag_effects_TwoStep.csv    nonzero diagonal (conditional variance) effects of TwoStep
##   fig_population_network.pdf  population-level networks B_0 of both methods
##   fig_covariate_effects.pdf   number of edges modified by each covariate
## =====================================================================
suppressPackageStartupMessages(library(igraph))
root <- file.path(Sys.getenv("DGGM_ROOT", "."), "realdata")
res_dir <- file.path(root, "results")
load(file.path(root, "gbm_clean.RData"))
fits <- list(RegGMM  = readRDS(file.path(res_dir, "fit_RegGMM.rds")),
             TwoStep = readRDS(file.path(res_dir, "fit_TwoStep.rds")))
genes <- colnames(Y_resid); covs <- c("population", colnames(Z)); p <- length(genes)
carriers <- c(population = NA, colSums(Z[, 1:118]), age = NA, gender = sum(Z[, "gender"]))
paper_snps <- c("rs6701524", "rs10509346", "rs10519201", "rs1347069", "rs503314", "rs306098")
ut <- upper.tri(diag(p))
## treat solver round-off (|value| < 1e-8, e.g. 1e-16 from the diagonal step) as zero
tol0 <- 1e-8
fits <- lapply(fits, function(f) {
  f$B <- lapply(f$B, function(M) { M[abs(M) < tol0] <- 0; M })
  f$Gamma[, -1][abs(f$Gamma[, -1]) < tol0] <- 0
  f
})

edge_table <- function(fit) {
  do.call(rbind, lapply(seq_along(fit$B), function(h) {
    idx <- which(ut & fit$B[[h]] != 0, arr.ind = TRUE)
    if (!nrow(idx)) return(NULL)
    data.frame(gene1 = genes[idx[, 1]], gene2 = genes[idx[, 2]], term = covs[h],
               value = fit$B[[h]][idx])
  }))
}
cov_table <- function(fit) {
  n_edges <- vapply(fit$B, function(M) sum(M[ut] != 0), numeric(1))
  n_diag  <- colSums(fit$Gamma != 0)
  data.frame(term = covs, carriers = carriers, n_edges = n_edges, n_diag = n_diag,
             in_kim_zhang = covs %in% paper_snps, row.names = NULL)
}

sink(file.path(res_dir, "summary.txt"), split = TRUE)
cat("GBM co-expression QTL data: n =", nrow(Y_resid), " p =", p, " q =", ncol(Z), "\n\n")
tabs <- list()
for (m in names(fits)) {
  f <- fits[[m]]; et <- edge_table(f); ct <- cov_table(f); tabs[[m]] <- ct
  write.csv(et, file.path(res_dir, sprintf("edges_%s.csv", m)), row.names = FALSE)
  write.csv(ct, file.path(res_dir, sprintf("covariates_%s.csv", m)), row.names = FALSE)
  any_edge <- Reduce(`|`, lapply(f$B, function(M) M != 0))[ut]
  cat("=====", m, sprintf("(%.1f min)", f$time_sec / 60), "=====\n")
  cat("edges in population network B_0:", ct$n_edges[1], "\n")
  cat("edges in the union graph (any term):", sum(any_edge), "\n")
  act <- ct[-1, ][ct$n_edges[-1] > 0, ]
  cat("covariates that modify the network:", nrow(act), "\n")
  if (nrow(act)) print(act[order(-act$n_edges), c("term", "carriers", "n_edges", "in_kim_zhang")], row.names = FALSE)
  if (m == "TwoStep") {
    dg <- ct[-1, ][ct$n_diag[-1] > 0, ]
    cat("\ncovariates with diagonal (conditional variance) effects:", nrow(dg), "\n")
    if (nrow(dg)) print(dg[order(-dg$n_diag), c("term", "carriers", "n_diag")], row.names = FALSE)
    idx <- which(f$Gamma[, -1] != 0, arr.ind = TRUE)
    if (nrow(idx)) write.csv(data.frame(gene = genes[idx[, 1]], term = covs[idx[, 2] + 1],
                                        gamma = f$Gamma[, -1][idx]),
                             file.path(res_dir, "diag_effects_TwoStep.csv"), row.names = FALSE)
    cat("nodes converged:", sum(f$converged), "/", p, "; iterations", paste(range(f$n_iter), collapse = "-"), "\n")
  }
  cat("\n")
}
## agreement between the two methods
B0 <- lapply(fits, function(f) f$B[[1]][ut] != 0)
cat("population edges: RegGMM", sum(B0$RegGMM), ", TwoStep", sum(B0$TwoStep),
    ", common", sum(B0$RegGMM & B0$TwoStep), "\n")
a <- tabs$RegGMM$term[-1][tabs$RegGMM$n_edges[-1] > 0]
b <- tabs$TwoStep$term[-1][tabs$TwoStep$n_edges[-1] > 0]
cat("network-modifying covariates: RegGMM only:", paste(setdiff(a, b), collapse = ", "),
    "\n  TwoStep only:", paste(setdiff(b, a), collapse = ", "),
    "\n  both:", paste(intersect(a, b), collapse = ", "), "\n")
cat("Kim & Zhang SNPs found by RegGMM:", paste(intersect(a, paper_snps), collapse = ", "),
    "\n                   by TwoStep:", paste(intersect(b, paper_snps), collapse = ", "), "\n")
sink()

## figure 1: population networks on a common layout
g_all <- graph_from_adjacency_matrix((Reduce(`+`, lapply(fits, function(f) f$B[[1]] != 0)) > 0) * 1,
                                     mode = "undirected", diag = FALSE)
V(g_all)$name <- genes
set.seed(1); lay <- layout_with_fr(g_all)
pdf(file.path(res_dir, "fig_population_network.pdf"), width = 12, height = 6)
par(mfrow = c(1, 2), mar = c(0, 0, 2, 0))
for (m in names(fits)) {
  A <- fits[[m]]$B[[1]]
  g <- graph_from_adjacency_matrix((A != 0) * 1, mode = "undirected", diag = FALSE)
  w <- A[ut][A[ut] != 0]
  # K_jk < 0 means positive partial correlation
  plot(g, layout = lay, vertex.size = 4, vertex.label = genes, vertex.label.cex = 0.45,
       vertex.color = ifelse(degree(g) > 0, "grey85", "white"), vertex.frame.color = "grey50",
       edge.color = ifelse(w < 0, "#D55E00", "#0072B2"), edge.width = 1,
       main = sprintf("%s: %d edges in B_0", m, ecount(g)))
}
dev.off()

## figure 2: number of edges modified by each covariate
pdf(file.path(res_dir, "fig_covariate_effects.pdf"), width = 12, height = 4.5)
M <- rbind(RegGMM = tabs$RegGMM$n_edges[-1], TwoStep = tabs$TwoStep$n_edges[-1])
keep <- colSums(M) > 0
if (any(keep)) {
  colnames(M) <- covs[-1]
  par(mar = c(7, 4, 2, 1))
  barplot(M[, keep, drop = FALSE], beside = TRUE, las = 2, cex.names = 0.7,
          col = c("grey60", "#D55E00"), legend.text = TRUE, args.legend = list(x = "topright"),
          ylab = "edges modified", main = "Covariate effects on the co-expression network")
}
dev.off()
cat("written to", res_dir, "\n")
