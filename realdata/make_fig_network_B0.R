## Figure 1 of the real-data section: baseline network B_0 (TwoStep). Connected genes in a stress layout;
## genes with no selected edges as open circles on a ring around them. Run from the repository root (or set DGGM_ROOT).
## Needs realdata/gbm_clean.RData and realdata/results/fit_TwoStep.rds (see realdata/README.md).
suppressPackageStartupMessages({library(ggplot2); library(igraph); library(ggraph)})
U <- Sys.getenv("DGGM_ROOT", ".")
suppressWarnings(load(file.path(U, "realdata", "gbm_clean.RData")))
f <- readRDS(file.path(U, "realdata", "results", "fit_TwoStep.rds"))
K <- f$B[[1]]; K[abs(K) < 1e-8] <- 0
g <- colnames(Y_resid); p <- length(g)
A <- (K != 0) * 1; diag(A) <- 0
G <- graph_from_adjacency_matrix(A, mode = "undirected"); V(G)$name <- g
deg <- degree(G); conn <- deg > 0
Gc <- induced_subgraph(G, which(conn))

## connected genes: stress layout scaled to the unit disc; isolated genes evenly on a ring around them
set.seed(1)
lc <- as.matrix(create_layout(Gc, layout = "stress")[, c("x", "y")])
lc <- sweep(lc, 2, colMeans(lc)); lc <- lc / max(sqrt(rowSums(lc^2)))
iso <- g[!conn]; th <- pi / 2 - 2 * pi * (seq_along(iso) - 0.5) / length(iso)
lay <- matrix(NA_real_, p, 2); lay[conn, ] <- lc; lay[!conn, ] <- 1.1 * cbind(cos(th), sin(th))
V(G)$iso <- !conn

fig <- ggraph(G, layout = "manual", x = lay[, 1], y = lay[, 2]) +
  geom_edge_link(edge_colour = "grey55", edge_alpha = 0.35, edge_width = 0.25) +
  geom_node_point(aes(filter = !iso), shape = 21, size = 3.2, fill = "#4C72B0", colour = "white", stroke = 0.4) +
  geom_node_point(aes(filter = iso), shape = 21, size = 3.2, fill = "white", colour = "#4C72B0", stroke = 0.6) +
  geom_node_text(aes(filter = !iso, label = name), size = 2.2, repel = TRUE, colour = "grey15",
                 max.overlaps = Inf, box.padding = 0.18, point.padding = 0.12, segment.colour = NA, seed = 1) +
  geom_node_text(aes(filter = iso, label = name), size = 2.2, vjust = 2.1, colour = "grey15") +
  coord_fixed(xlim = c(-1.2, 1.2), ylim = c(-1.2, 1.2), expand = FALSE, clip = "off") +
  theme_void() + theme(plot.margin = margin(6, 6, 6, 6))
out <- Sys.getenv("FIG_OUT", file.path(U, "realdata", "results", "fig_gbm_network_B0.pdf"))
ggsave(out, fig, width = 6.6, height = 6.6, device = cairo_pdf)
cat("connected", sum(conn), "isolated", sum(!conn), "edges", ecount(G), "\n")
