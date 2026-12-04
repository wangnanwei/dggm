## Figures for the real data section (output: realdata/latex/fig_gbm_*.pdf)
suppressPackageStartupMessages({ library(ggplot2); library(igraph) })
root <- file.path(Sys.getenv("DGGM_ROOT", "."), "realdata")
load(file.path(root, "gbm_clean.RData")); rd <- file.path(root, "results"); od <- file.path(root, "latex")
fits <- list(RegGMM = readRDS(file.path(rd, "fit_RegGMM.rds")), TwoStep = readRDS(file.path(rd, "fit_TwoStep.rds")))
fits <- lapply(fits, function(x) { x$B <- lapply(x$B, function(M) { M[abs(M) < 1e-8] <- 0; M })
  x$Gamma[, -1][abs(x$Gamma[, -1]) < 1e-8] <- 0; x })
g <- colnames(Y_resid); p <- length(g); cv <- c("baseline", colnames(Z)); ut <- upper.tri(diag(p))
grp <- factor(rep(c("Growth factors\n& receptors", "Ca2+ / PKC", "Ras-Raf-MEK-ERK", "PI3K-Akt-mTOR", "Cell cycle / p53"),
                  c(9, 18, 17, 11, 18)), levels = c("Growth factors\n& receptors", "Ca2+ / PKC", "Ras-Raf-MEK-ERK", "PI3K-Akt-mTOR", "Cell cycle / p53"))
theme_set(theme_bw(base_size = 9))

## Fig 1: baseline partial correlations, upper triangle TwoStep, lower triangle RegGMM
pc <- function(f) { K <- f$B[[1]]; d <- exp(f$Gamma[, 1]); R <- -K / sqrt(outer(d, d)); diag(R) <- NA; R }
RT <- pc(fits$TwoStep); RR <- pc(fits$RegGMM)
M <- matrix(NA, p, p); M[ut] <- RT[ut]; M[lower.tri(M)] <- RR[lower.tri(RR)]
df <- data.frame(row = rep(seq_len(p), p), col = rep(seq_len(p), each = p), v = as.vector(M))
df$v[df$v == 0] <- NA
brk <- cumsum(table(grp))[-5] + 0.5
p1 <- ggplot(df, aes(col, p + 1 - row, fill = v)) + geom_tile() +
  scale_fill_gradient2(low = "#0072B2", mid = "white", high = "#D55E00", midpoint = 0, na.value = "grey97",
                       limits = c(-0.3, 0.3), oob = scales::squish, name = "partial\ncorrelation") +
  geom_vline(xintercept = brk, linewidth = 0.3, colour = "grey40") +
  geom_hline(yintercept = p + 1 - brk, linewidth = 0.3, colour = "grey40") +
  geom_abline(slope = -1, intercept = p + 1, linewidth = 0.2, colour = "grey40") +
  scale_x_continuous(breaks = seq_len(p), labels = g, expand = c(0, 0), position = "top") +
  scale_y_continuous(breaks = p + 1 - seq_len(p), labels = g, expand = c(0, 0)) +
  annotate("text", x = p - 2, y = p - 4, label = "TwoStep", hjust = 1, size = 3.2, fontface = "bold") +
  annotate("text", x = 4, y = 6, label = "RegGMM", hjust = 0, size = 3.2, fontface = "bold") +
  coord_fixed() + labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 90, hjust = 0, vjust = 0.5, size = 4.3), axis.text.y = element_text(size = 4.3),
        panel.grid = element_blank())
ggsave(file.path(od, "fig_gbm_baseline.pdf"), p1, width = 7, height = 6.2)

## Fig 2: (a) edges modified vs number of carriers; (b) age effects on the diagonal (TwoStep)
car <- c(colSums(Z[, 1:118]))
ne <- do.call(rbind, lapply(names(fits), function(m) data.frame(method = m, snp = colnames(Z)[1:118], carriers = car,
        edges = sapply(fits[[m]]$B[2:119], function(M) sum(M[ut] != 0)))))
kz <- c("rs6701524", "rs10509346", "rs10519201", "rs1347069", "rs503314", "rs306098")
ne$kz <- ne$snp %in% kz
p2a <- ggplot(subset(ne, edges > 0), aes(carriers, edges, colour = method, shape = kz)) +
  geom_vline(xintercept = 10, linetype = 2, colour = "grey60") +
  geom_point(size = 1.8, alpha = 0.8) + scale_x_log10() +
  scale_colour_manual(values = c(RegGMM = "grey45", TwoStep = "#D55E00"), name = NULL) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), labels = c("other SNPs", "reported by Kim & Zhang"), name = NULL) +
  labs(x = "number of carriers (log scale)", y = "number of edges modified", title = "(a) SNP effects on the network") +
  theme(legend.position = "inside", legend.position.inside = c(0.72, 0.75), legend.background = element_blank(),
        legend.key.size = unit(0.35, "cm"))
a <- fits$TwoStep$Gamma[, match("age", cv)]
da <- data.frame(gene = g[a != 0], v = a[a != 0]); da$gene <- factor(da$gene, levels = da$gene[order(da$v)])
p2b <- ggplot(da, aes(v, gene, fill = v > 0)) + geom_col(width = 0.7) + geom_vline(xintercept = 0) +
  scale_fill_manual(values = c(`TRUE` = "#D55E00", `FALSE` = "#0072B2"), guide = "none") +
  labs(x = expression("estimated " * group("[", hat(B)[age], "]")[jj] * " (per SD of age)"), y = NULL,
       title = "(b) Age effects on the diagonal")
pdf(file.path(od, "fig_gbm_covariates.pdf"), width = 7.2, height = 3.2)
grid::grid.newpage(); lay <- grid::grid.layout(1, 2, widths = c(1.15, 1))
grid::pushViewport(grid::viewport(layout = lay))
print(p2a, vp = grid::viewport(layout.pos.col = 1)); print(p2b, vp = grid::viewport(layout.pos.col = 2))
dev.off()

## Fig 3: SNP-specific networks B_h for rs6701524 (MTOR) and rs10509346 (CAMK2G)
pdf(file.path(od, "fig_gbm_snp_networks.pdf"), width = 7.2, height = 3.4)
par(mfrow = c(1, 2), mar = c(0.5, 0.5, 2, 0.5))
for (s in c("rs6701524", "rs10509346")) {
  h <- match(s, cv); T <- fits$TwoStep$B[[h]]; R <- fits$RegGMM$B[[h]]
  idx <- which(ut & T != 0, arr.ind = TRUE)
  el <- cbind(g[idx[, 1]], g[idx[, 2]]); gr <- graph_from_edgelist(el, directed = FALSE)
  both <- R[idx] != 0
  set.seed(3); lay <- layout_with_fr(gr)
  plot(gr, layout = lay, vertex.size = 22, vertex.color = "grey92", vertex.frame.color = "grey50",
       vertex.label.cex = 0.6, vertex.label.color = "black",
       edge.color = ifelse(T[idx] > 0, "#0072B2", "#D55E00"), edge.lty = ifelse(both, 1, 2), edge.width = 1.8,
       main = sprintf("%s (%d carriers)", s, sum(Z[, s])), cex.main = 0.9, font.main = 1)
}
dev.off()
cat("figures written\n")
