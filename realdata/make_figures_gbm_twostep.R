## Figures for the real-data section, TwoStep only (output: manuscript/ and realdata/latex/)
suppressPackageStartupMessages({ library(ggplot2); library(igraph) })
root <- Sys.getenv("DGGM_ROOT", ".")
rd <- file.path(root, "realdata", "results")
outs <- c(file.path(root, "manuscript"), file.path(root, "realdata", "latex"))
load(file.path(root, "realdata", "gbm_clean.RData"))
f <- readRDS(file.path(rd, "fit_TwoStep.rds"))
f$B <- lapply(f$B, function(M) { M[abs(M) < 1e-8] <- 0; M })
f$Gamma[, -1][abs(f$Gamma[, -1]) < 1e-8] <- 0
g <- colnames(Y_resid); p <- length(g); cv <- c("baseline", colnames(Z)); ut <- upper.tri(diag(p))
grp <- factor(rep(c("Growth factors\n& receptors", "Ca2+ / PKC", "Ras-Raf-MEK-ERK", "PI3K-Akt-mTOR", "Cell cycle / p53"),
                  c(9, 18, 17, 11, 18)), levels = c("Growth factors\n& receptors", "Ca2+ / PKC", "Ras-Raf-MEK-ERK", "PI3K-Akt-mTOR", "Cell cycle / p53"))
theme_set(theme_bw(base_size = 9))

## Fig 1: baseline partial correlations (symmetric)
K <- f$B[[1]]; d <- exp(f$Gamma[, 1]); R <- -K / sqrt(outer(d, d)); diag(R) <- NA
df <- data.frame(row = rep(seq_len(p), p), col = rep(seq_len(p), each = p), v = as.vector(R))
df$v[df$v == 0] <- NA
brk <- cumsum(table(grp))[-5] + 0.5
p1 <- ggplot(df, aes(col, p + 1 - row, fill = v)) + geom_tile() +
  scale_fill_gradient2(low = "#0072B2", mid = "white", high = "#D55E00", midpoint = 0, na.value = "grey97",
                       limits = c(-0.3, 0.3), oob = scales::squish, name = "partial\ncorrelation") +
  geom_vline(xintercept = brk, linewidth = 0.3, colour = "grey40") +
  geom_hline(yintercept = p + 1 - brk, linewidth = 0.3, colour = "grey40") +
  scale_x_continuous(breaks = seq_len(p), labels = g, expand = c(0, 0), position = "top") +
  scale_y_continuous(breaks = p + 1 - seq_len(p), labels = g, expand = c(0, 0)) +
  coord_fixed() + labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 90, hjust = 0, vjust = 0.5, size = 4.3), axis.text.y = element_text(size = 4.3),
        panel.grid = element_blank())

## Node-link plot of the fitted baseline network B_0, retaining isolated genes.
K0 <- f$B[[1]]
idx0 <- which(ut & K0 != 0, arr.ind = TRUE)
G0 <- graph_from_adjacency_matrix((K0 != 0) * 1, mode = "undirected", diag = FALSE)
V(G0)$name <- g
E(G0)$pcor <- -K0[idx0] / sqrt(exp(f$Gamma[idx0[, 1], 1]) * exp(f$Gamma[idx0[, 2], 1]))
deg0 <- degree(G0)
hub_names <- c("MAPK3", "CDKN1A", "CALM1", "PRKCA", "DDB2", "PDGFRB")
isolated <- which(deg0 == 0)
Gnet <- induced_subgraph(G0, which(deg0 > 0))
set.seed(1)
lay_net <- layout_with_fr(Gnet, niter = 2000)
lay_net <- norm_coords(lay_net, xmin = -1.1, xmax = 1.1, ymin = -1, ymax = 1)
lay0 <- matrix(NA_real_, nrow = vcount(G0), ncol = 2)
lay0[which(deg0 > 0), ] <- lay_net
iso_pos <- rbind(cbind(c(-0.72, 0, 0.72), rep(1.15, 3)),
                 cbind(rep(1.35, 3), c(0.65, 0, -0.65)),
                 cbind(c(-0.9, -0.3, 0.3, 0.9), rep(-1.15, 4)),
                 cbind(rep(-1.35, 3), c(0.65, 0, -0.65)))
lay0[isolated, ] <- iso_pos
V(G0)$mean_expr <- colMeans(Y_raw, na.rm = TRUE)
V(G0)$isolated <- deg0 == 0
E(G0)$abs_B0 <- abs(K0[idx0])
E(G0)$pcor_sign <- factor(ifelse(E(G0)$pcor > 0, "positive", "negative"),
                          levels = c("positive", "negative"))
pnet <- ggraph::ggraph(G0, layout = "manual", x = lay0[, 1], y = lay0[, 2]) +
  ggraph::geom_edge_link(ggplot2::aes(edge_colour = pcor_sign, edge_linetype = pcor_sign,
                                      edge_width = abs_B0), alpha = 0.38) +
  ggraph::scale_edge_colour_manual(values = c(positive = "#C51B29", negative = "grey25"), guide = "none") +
  ggraph::scale_edge_linetype_manual(values = c(positive = "dashed", negative = "solid"), guide = "none") +
  ggraph::scale_edge_width(range = c(0.12, 0.72), guide = "none") +
  ggraph::geom_node_point(ggplot2::aes(size = mean_expr, fill = isolated), shape = 21,
                          colour = "grey35", stroke = 0.35) +
  ggplot2::scale_size_continuous(range = c(2.0, 4.4), guide = "none") +
  ggplot2::scale_fill_manual(values = c(`FALSE` = "grey88", `TRUE` = "white"), guide = "none") +
  ggraph::geom_node_text(ggplot2::aes(label = name), repel = TRUE, color = "#143A7B",
                         size = 2.15, max.overlaps = Inf, box.padding = 0.38,
                         point.padding = 0.1, force = 8, force_pull = 0.01,
                         max.time = 15, max.iter = 100000, direction = "both", seed = 1,
                         min.segment.length = 0, segment.colour = "grey70", segment.size = 0.12) +
  ggplot2::coord_equal(xlim = c(-1.65, 1.65), ylim = c(-1.45, 1.45), expand = FALSE, clip = "off") +
  ggplot2::labs(title = "population level") +
  ggplot2::theme_void() +
  ggplot2::theme(plot.margin = ggplot2::margin(18, 38, 18, 38), legend.position = "none",
                 plot.title = ggplot2::element_text(size = 11, face = "bold", hjust = 0.5))

## Fig 2: (a) edges modified vs number of carriers; (b) age effects on the diagonal
car <- colSums(Z[, 1:118])
ne <- data.frame(snp = colnames(Z)[1:118], carriers = car,
                 edges = sapply(f$B[2:119], function(M) sum(M[ut] != 0)))
kz <- c("rs6701524", "rs10509346", "rs10519201", "rs1347069", "rs503314", "rs306098")
ne$kz <- ne$snp %in% kz
p2a <- ggplot(subset(ne, edges > 0), aes(carriers, edges, shape = kz)) +
  geom_point(size = 1.8, alpha = 0.8, colour = "#D55E00") + scale_x_log10() +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17), labels = c("other SNPs", "reported by Kim & Zhang"), name = NULL) +
  labs(x = "number of carriers (log scale)", y = "number of edges modified", title = "(a) SNP effects on the network") +
  theme(legend.position = "inside", legend.position.inside = c(0.72, 0.75), legend.background = element_blank(),
        legend.key.size = unit(0.35, "cm"))
a <- f$Gamma[, match("age", cv)]
da <- data.frame(gene = g[a != 0], v = a[a != 0]); da$gene <- factor(da$gene, levels = da$gene[order(da$v)])
p2b <- ggplot(da, aes(v, gene, fill = v > 0)) + geom_col(width = 0.7) + geom_vline(xintercept = 0) +
  scale_fill_manual(values = c(`TRUE` = "#D55E00", `FALSE` = "#0072B2"), guide = "none") +
  labs(x = expression("estimated " * group("[", hat(B)[age], "]")[jj] * " (per SD of age)"), y = NULL,
       title = "(b) Age effects on the diagonal")

## Fig 3: SNP-specific networks B_h for rs6701524 (MTOR) and rs10509346 (CAMK2G)
net <- function(s) {
  h <- match(s, cv); T <- f$B[[h]]
  idx <- which(ut & T != 0, arr.ind = TRUE)
  el <- cbind(g[idx[, 1]], g[idx[, 2]]); gr <- graph_from_edgelist(el, directed = FALSE)
  set.seed(3); lay <- layout_with_fr(gr)
  plot(gr, layout = lay, vertex.size = 22, vertex.color = "grey92", vertex.frame.color = "grey50",
       vertex.label.cex = 0.6, vertex.label.color = "black",
       edge.color = ifelse(T[idx] > 0, "#0072B2", "#D55E00"), edge.width = 1.8,
       main = sprintf("%s (%d carriers)", s, sum(Z[, s])), cex.main = 0.9, font.main = 1)
}

for (od in outs) {
  ggsave(file.path(od, "fig_gbm_baseline.pdf"), p1, width = 7, height = 6.2)
  ggsave(file.path(od, "fig_gbm_network_B0.pdf"), pnet, width = 8.2, height = 6.2)
  pdf(file.path(od, "fig_gbm_covariates.pdf"), width = 7.2, height = 3.2)
  grid::grid.newpage(); lay <- grid::grid.layout(1, 2, widths = c(1.15, 1))
  grid::pushViewport(grid::viewport(layout = lay))
  print(p2a, vp = grid::viewport(layout.pos.col = 1)); print(p2b, vp = grid::viewport(layout.pos.col = 2))
  dev.off()
  pdf(file.path(od, "fig_gbm_snp_networks.pdf"), width = 7.2, height = 3.4)
  par(mfrow = c(1, 2), mar = c(0.5, 0.5, 2, 0.5))
  for (s in c("rs6701524", "rs10509346")) net(s)
  dev.off()
}

## numbers quoted in the text
deg <- rowSums(f$B[[1]] != 0)
cat("symmetric:", isSymmetric(f$B[[1]]), "\n")
cat("edges B0:", sum(f$B[[1]][ut] != 0), " isolated:", sum(deg == 0), "\n")
cat("mean/max degree:", round(mean(deg), 1), max(deg), "\n")
hub <- sort(deg, decreasing = TRUE)[1:6]; print(hub)
cat("median |partial corr| of B0 edges:", round(median(abs(R[ut][R[ut] != 0])), 3), "\n")
cat("covariates modifying network:", sum(ne$edges > 0), " cov-specific edges:", sum(ne$edges), "\n")
cat("median edges per modifying SNP:", median(ne$edges[ne$edges > 0]), "\n")
cat("covariates with diagonal effect:", sum(colSums(f$Gamma[, -1] != 0) > 0),
    " genes with age effect:", sum(f$Gamma[, match("age", cv)] != 0), "\n")
