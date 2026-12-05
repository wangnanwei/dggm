## Figure 1 of the real-data section: baseline network B_0 (TwoStep), circular layout by KEGG module,
## edges bundled through the module hierarchy. Run from the repository root (or set DGGM_ROOT).
## Needs realdata/gbm_clean.RData and realdata/results/fit_TwoStep.rds (see realdata/README.md).
suppressPackageStartupMessages({library(ggplot2); library(igraph); library(ggraph)})
U <- Sys.getenv("DGGM_ROOT", ".")
suppressWarnings(load(file.path(U, "realdata", "gbm_clean.RData")))
f <- readRDS(file.path(U, "realdata", "results", "fit_TwoStep.rds"))
f$B <- lapply(f$B, function(M) { M[abs(M) < 1e-8] <- 0; M })
g <- colnames(Y_resid); p <- length(g); ut <- upper.tri(diag(p))
mods <- c("Growth factors & receptors", "Ca2+ / PKC", "Ras-Raf-MEK-ERK", "PI3K-Akt-mTOR", "Cell cycle / p53")
grp <- factor(rep(mods, c(9, 18, 17, 11, 18)), levels = mods)

## baseline partial correlations
K <- f$B[[1]]; d <- exp(f$Gamma[, 1]); R <- -K / sqrt(outer(d, d))
idx <- which(ut & K != 0, arr.ind = TRUE)
ed <- data.frame(from = g[idx[, 1]], to = g[idx[, 2]], pcor = R[idx])
ed$sign <- factor(ifelse(ed$pcor > 0, "positive", "negative"), levels = c("positive", "negative"))
ed$w <- abs(ed$pcor); ed <- ed[order(ed$w), ]          # strong edges drawn last (on top)
deg <- rowSums(K != 0) - (diag(K) != 0)

## hierarchy root -> module -> gene, used for the circular layout and edge bundling
hier <- rbind(data.frame(from = "root", to = mods), data.frame(from = as.character(grp), to = g))
vert <- data.frame(name = c("root", mods, g),
                   module = factor(c(NA, mods, as.character(grp)), levels = mods),
                   degree = c(NA, rep(NA, 5), deg), leaf = c(FALSE, rep(FALSE, 5), rep(TRUE, p)))
G <- graph_from_data_frame(hier, vertices = vert)
lay <- create_layout(G, layout = "dendrogram", circular = TRUE)
## rotate so the first module starts at 12 o'clock and modules run clockwise
th <- atan2(lay$y, lay$x); r <- sqrt(lay$x^2 + lay$y^2); th0 <- th[match(g[1], lay$name)]
th <- pi/2 - (th0 - th) - 0.04; lay$x <- r * cos(th); lay$y <- r * sin(th)
lf <- lay$leaf
lay$ang <- ifelse(lf, atan2(lay$y, lay$x) * 180 / pi, NA)
lay$lab_ang <- ifelse(lay$ang > 90 | lay$ang < -90, lay$ang + 180, lay$ang)
lay$hj <- ifelse(lay$ang > 90 | lay$ang < -90, 1, 0)
lay$iso <- lf & lay$degree == 0
from <- match(ed$from, lay$name); to <- match(ed$to, lay$name)

pal <- c("#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#7F7F7F")   # Okabe-Ito
names(pal) <- mods
fig <- ggraph(lay) +
  geom_conn_bundle(data = get_con(from = from, to = to, sign = ed$sign, w = ed$w),
                   aes(edge_colour = sign, edge_alpha = w, edge_width = w), tension = 0.75, n = 30) +
  scale_edge_colour_manual(values = c(positive = "#C0392B", negative = "#2166AC"), name = "Partial correlation") +
  scale_edge_alpha_continuous(range = c(0.12, 0.9), guide = "none") +
  scale_edge_width_continuous(range = c(0.15, 1.3), name = "|partial correlation|",
                              breaks = c(0.05, 0.1, 0.2)) +
  geom_node_point(aes(filter = leaf & !iso, colour = module, size = degree)) +
  geom_node_point(aes(filter = iso, colour = module), shape = 1, size = 1.6, stroke = 0.6, show.legend = FALSE) +
  scale_colour_manual(values = pal, breaks = mods, name = "KEGG module", drop = FALSE) +
  scale_size_continuous(range = c(1.2, 4), name = "Degree", breaks = c(5, 10, 20)) +
  geom_node_text(aes(filter = leaf, x = x * 1.07, y = y * 1.07, label = name, angle = lab_ang, hjust = hj,
                     colour = module), size = 2.3, show.legend = FALSE) +
  coord_fixed(clip = "off") + expand_limits(x = c(-1.3, 1.3), y = c(-1.3, 1.3)) +
  theme_void(base_size = 9) +
  theme(legend.position = "right", legend.box = "vertical", legend.spacing.y = unit(2, "pt"),
        legend.key.height = unit(10, "pt"), legend.title = element_text(face = "bold", size = 8),
        legend.text = element_text(size = 7), plot.margin = margin(4, 4, 4, 4)) +
  guides(edge_colour = guide_legend(order = 1, override.aes = list(edge_width = 1, edge_alpha = 1)),
         edge_width = guide_legend(order = 2), colour = guide_legend(order = 3, override.aes = list(size = 2.5)),
         size = guide_legend(order = 4))
out <- Sys.getenv("FIG_OUT", file.path(U, "realdata", "results", "fig_gbm_network_B0.pdf"))
ggsave(out, fig, width = 7.2, height = 5.6, device = cairo_pdf)
cat("edges", nrow(ed), "pos", sum(ed$sign=="positive"), "neg", sum(ed$sign=="negative"), "isolated", sum(deg==0), "\n")
