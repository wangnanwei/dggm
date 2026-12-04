## Tables and figure of the simulation section of the manuscript (Scenario 1 = study 12,
## Scenario 2 = study 14, 100 replicates each). Input: metrics.csv of report12_100 and
## report14_100 (one row per replicate and method). Output: sim/tab_*.tex, sim/fig_sim_boxplots.pdf
args <- commandArgs(TRUE)
f12 <- if (length(args) >= 1) args[1] else "report12_100/metrics.csv"
f14 <- if (length(args) >= 2) args[2] else "report14_100/metrics.csv"
out <- if (length(args) >= 3) args[3] else "sim"
dir.create(out, showWarnings = FALSE)
d1 <- read.csv(f12); d2 <- read.csv(f14)
d1$FP_diagonly <- d1$FP_cov6_10; d2$FP_diagonly <- d2$FP_g3
d1$FP_noise2 <- d1$FP_cov11_100; d2$FP_noise2 <- d2$FP_noise
meths <- c("Lasso", "RegGMM", "TwoStep-DGGM"); ns <- c(500, 1000, 2000, 3000)
lab <- c(Lasso = "Lasso", RegGMM = "RegGMM", "TwoStep-DGGM" = "TwoStep")
ms <- function(d, v, n, m, scale = 1) { x <- d[d$n == n & d$method == m, v] * scale
  c(mean(x), sd(x) / sqrt(length(x))) }
fmt <- function(v, dig) sprintf(paste0("%.", dig, "f (%.", dig, "f)"), v[1], v[2])
## one table: columns = list(list(data, var, digits, scale, better = "max"/"min"/NA))
make_tab <- function(cols, header, caption, label, file, colspec) {
  L <- c("\\begin{table}[htbp]", "\\centering", "\\footnotesize", sprintf("\\caption{%s}", caption),
         sprintf("\\label{%s}", label), "\\resizebox{\\textwidth}{!}{%",
         sprintf("\\begin{tabular}{%s}", colspec), "\\toprule", header, "\\midrule")
  for (n in ns) {
    cell <- lapply(cols, function(cl) {
      v <- sapply(meths, function(m) ms(cl$d, cl$v, n, m, cl$s))
      txt <- apply(v, 2, fmt, dig = cl$dig)
      if (!is.na(cl$b)) { mm <- round(v[1, ], cl$dig)
        best <- if (cl$b == "max") max(mm) else min(mm)
        txt[mm == best] <- paste0("\\textbf{", txt[mm == best], "}") }
      txt })
    for (k in seq_along(meths)) {
      row <- c(if (k == 1) sprintf("\\multirow{3}{*}{%d}", n) else "", lab[meths[k]],
               sapply(cell, `[`, k))
      L <- c(L, paste(paste(row, collapse = " & "), "\\\\"))
    }
    if (n != max(ns)) L <- c(L, "\\midrule")
  }
  writeLines(c(L, "\\bottomrule", "\\end{tabular}}", "\\end{table}"), file.path(out, file))
}
C <- function(d, v, dig, s = 1, b = NA) list(d = d, v = v, dig = dig, s = s, b = b)
hdr2 <- function(a, k) paste0(" & & \\multicolumn{", k, "}{c}{Scenario 1} & \\multicolumn{", k,
                              "}{c}{Scenario 2} \\\\\n\\cmidrule(lr){3-", 2 + k, "}\\cmidrule(lr){",
                              3 + k, "-", 2 + 2 * k, "}\n$n$ & Method & ", a, " & ", a, " \\\\")

make_tab(list(C(d1, "TPR_B", 3, b = "max"), C(d1, "FPR_B", 2, 1000, "min"), C(d1, "prec", 3, b = "max"),
              C(d2, "TPR_B", 3, b = "max"), C(d2, "FPR_B", 2, 1000, "min"), C(d2, "prec", 3, b = "max")),
  hdr2("TPR & FPR ($\\times 10^{3}$) & Precision", 3),
  "Edge selection: mean (standard error) over 100 replicates of the true and false positive rates of the nonzero off-diagonal terms $[\\hat B_h]_{jk}$, $j<k$, $h=0,\\ldots,q$, and the precision TP$/($TP$+$FP$)$. Scenario 1 has 151 true and 123{,}574 null terms, Scenario 2 has 205 true and 123{,}520 null terms. The best mean is in bold.",
  "tab:sim_selection", "tab_sim_selection.tex", "llcccccc")

make_tab(list(C(d1, "TPR_X", 2, b = "max"), C(d1, "FPR_X", 3, b = "min"), C(d1, "FP_diagonly", 1, b = "min"),
              C(d2, "TPR_X", 2, b = "max"), C(d2, "FPR_X", 3, b = "min"), C(d2, "FP_diagonly", 1, b = "min")),
  hdr2("TPR$_X$ & FPR$_X$ & FP$_{\\mathrm{diag}}$", 3),
  "Covariate selection: mean (standard error) over 100 replicates. A covariate $h\\geq1$ is selected if $[\\hat B_h]_{jk}\\neq0$ for at least one pair $j<k$; TPR$_X$ and FPR$_X$ are computed over the covariates with and without off-diagonal effects. FP$_{\\mathrm{diag}}$ is the number of false off-diagonal terms on the diagonal-only covariates (6--10 in Scenario 1, 11--15 in Scenario 2). The best mean is in bold.",
  "tab:sim_covsel", "tab_sim_covsel.tex", "llcccccc")

make_tab(list(C(d1, "err_B", 2, b = "min"), C(d1, "err_K_off", 2, b = "min"), C(d1, "err_K", 1, b = "min"), C(d1, "err_Gamma", 1, b = "min"),
              C(d2, "err_B", 2, b = "min"), C(d2, "err_K_off", 2, b = "min"), C(d2, "err_K", 1, b = "min"), C(d2, "err_Gamma", 1, b = "min")),
  hdr2("Err$(B)$ & Err$(K)_{\\mathrm{off}}$ & Err$(K)$ & Err$(\\Gamma)$", 4),
  "Estimation error: mean (standard error) over 100 replicates. Lasso and RegGMM estimate a constant diagonal. The best mean is in bold.",
  "tab:sim_estimation", "tab_sim_estimation.tex", "llcccccccc")

## numbers used in the text
num <- function(d, v, n, m, s = 1) ms(d, v, n, m, s)[1]
pr <- function(...) cat(sprintf(...), "\n")
for (sc in 1:2) { d <- list(d1, d2)[[sc]]
  for (n in ns) {
    a <- d[d$n == n & d$method == "TwoStep-DGGM", ]; b <- d[d$n == n & d$method == "RegGMM", ]
    a <- a[order(a$r), ]; b <- b[order(b$r), ]
    pr("S%d n=%d dTP=%.1f dFP=%.1f TPmore=%d FPfewer=%d TPR_G=%.3f FPR_G=%.3f conv-iter? FPnoise TS=%.1f RG=%.1f emptyTS=%d emptyRG=%d",
       sc, n, mean(a$TP - b$TP), mean(a$FP - b$FP), sum(a$TP > b$TP), sum(a$FP < b$FP),
       mean(a$TPR_G), mean(a$FPR_G), mean(a$FP_noise2), mean(b$FP_noise2), sum(a$empty), sum(b$empty))
  } }

## figure: 2 x 4 boxplots
cols <- c("#1b9e77", "#d95f02", "#7570b3")
grDevices::pdf(file.path(out, "fig_sim_boxplots.pdf"), width = 9.5, height = 5.4)
op <- par(mfrow = c(2, 4), mar = c(3.6, 3.8, 2.4, 0.6), mgp = c(2.2, 0.7, 0))
pan <- list(c("TPR_B", "TPR", 1), c("FPR_B", "FPR (x 1000)", 1000), c("prec", "Precision", 1),
            c("err_K_off", "Err(K) off-diagonal", 1))
for (sc in 1:2) { d <- list(d1, d2)[[sc]]
  for (k in seq_along(pan)) {
    v <- pan[[k]]; x <- d[[v[1]]] * as.numeric(v[3])
    g <- factor(paste(d$n, d$method), levels = as.vector(t(outer(ns, meths, paste))))
    ylim <- if (v[1] == "err_K_off") range(stats::quantile(x, c(0, 0.995))) else range(x)
    at <- as.vector(sapply(seq_along(ns) - 1, function(i) i * 4 + 1:3))
    boxplot(x ~ g, at = at, col = rep(cols, length(ns)), xaxt = "n", outline = FALSE,
            ylim = ylim, xlab = "n", ylab = "", main = sprintf("Scenario %d: %s", sc, v[2]),
            cex.main = 1, boxwex = 0.8)
    axis(1, at = (seq_along(ns) - 1) * 4 + 2, labels = ns)
    if (sc == 1 && k == 1) legend("bottomright", legend = c("Lasso", "RegGMM", "TwoStep"),
                                  fill = cols, bty = "n", cex = 0.9)
  } }
par(op); grDevices::dev.off()
cat("written to", out, "\n")
