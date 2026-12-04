## =====================================================================
## Report tables and figure for study 12 with 100 replications, run on four computers
## (one per sample size n = 500, 1000, 2000, 3000; results folders sim12_n<n>_results).
## Usage: put the four results folders in dggm_code/results/ (unpack the .tar.gz files there),
##   then from dggm_code:  Rscript reports/make_report12_100.R   (or Source it in RStudio)
## Re-assembles every replicate from the node fits exactly as the engine does (min-magnitude
## AND symmetrisation), evaluates it with R/evaluate.R, adds block counts, covariate selection
## and paired differences, and writes results/report12_100/ (metrics.csv, tab_*.tex, boxplots.pdf,
## numbers.tex). The data pool (300000 rows) is regenerated from seed 2031; row k is the same as
## on the four computers.
## =====================================================================
ns_all <- c(500, 1000, 2000, 3000)
## ---- working directory: the dggm_code folder (works from dggm_code or this file's folder) ----
for (d_ in c(".", "..", file.path("..", ".."))) if (file.exists(file.path(d_, "R", "sim_data.R"))) { setwd(d_); break }
if (!file.exists(file.path("R", "sim_data.R")))
  stop("Set the working directory to the dggm_code folder (Session > Set Working Directory > Choose Directory).")
res_dir_of <- function(n) file.path("results", sprintf("sim12_n%d_results", n))
out_dir <- file.path("results", "report12_100")
cfg <- list(b_scale = 2)
dir.create(out_dir, showWarnings = FALSE)
source(file.path("R", "build_graph.R")); source(file.path("R", "sim_data.R")); source(file.path("R", "evaluate.R"))
pool_file <- file.path("data", "sim12_pool_300000.rds")
if (file.exists(pool_file)) pool <- readRDS(pool_file) else {
  set.seed(2031); graph <- build_graph(p = 50, qe = 6)
  for (h in 2:6) { dg <- diag(graph$precisionmatrix[[h]]); graph$precisionmatrix[[h]] <- graph$precisionmatrix[[h]] * 2
    diag(graph$precisionmatrix[[h]]) <- dg }
  pool <- sim_data(300000, q = 100, pms = graph$precisionmatrix, seed = 2031, verbose = FALSE,
                   diag_idx = 6:10, nu_intercept = 0.8, nu_range = c(0.4, 0.8), bin_idx = NULL)
  saveRDS(pool, pool_file) }
p <- nrow(pool$nu); q <- ncol(pool$X); qe <- length(pool$pms)
## sample sizes and replicates: complete replicates in each results folder
nr <- do.call(rbind, lapply(ns_all, function(n) {
  nf <- list.files(file.path(res_dir_of(n), "nodes"), "^(Lasso|RegGMM|TwoStep)_n[0-9]+_r[0-9]+_j[0-9]+\\.rds$")
  key <- table(sub("^[A-Za-z]+_(n[0-9]+_r[0-9]+)_j.*$", "\\1", nf)); key <- names(key)[key == 150]
  if (!length(key)) return(NULL)
  data.frame(n = as.integer(sub("^n([0-9]+)_.*", "\\1", key)), r = as.integer(sub(".*_r([0-9]+)$", "\\1", key))) }))
ns <- sort(unique(nr$n))
reps_of <- function(n) sort(nr$r[nr$n == n])
nrep <- min(sapply(ns, function(n) length(reps_of(n))))
cat("sample sizes:", ns, "; replicates per n:", sapply(ns, function(n) length(reps_of(n))), "\n")
## wall-clock time of each run, from its log
wall_of <- sapply(ns, function(n) { L <- readLines(file.path(res_dir_of(n), "log.txt"))
  tt <- as.POSIXct(substr(L, 1, 19), format = "%Y-%m-%d %H:%M:%S")
  as.numeric(difftime(max(tt, na.rm = TRUE), min(tt, na.rm = TRUE), units = "hours")) })
meths <- c("Lasso", "RegGMM", "TwoStep-DGGM"); mfile <- c("Lasso", "RegGMM", "TwoStep")
up <- upper.tri(diag(p))
symm <- function(M) { out <- ifelse(abs(M) <= abs(t(M)), M, t(M))
  out[M == 0 | t(M) == 0] <- 0; diag(out) <- 0; out }
Tm <- sapply(0:q, function(h) if (h < qe) pool$pms[[h + 1]][up] != 0 else rep(FALSE, sum(up)))
blocks <- list(B0 = 1, cov1_5 = 2:6, cov6_10 = 7:11, cov11_100 = 12:(q + 1))   # columns of Tm
act <- colSums(Tm[, -1]) > 0
auc <- function(s, a) { r <- rank(s); (sum(r[a]) - sum(a) * (sum(a) + 1) / 2) / (sum(a) * sum(!a)) }

one_rep <- function(n, r) {
  rows <- list(); conv <- list()
  ds <- get_replicate(pool, n, r)
  for (k in 1:3) {
    m <- mfile[k]
    res <- lapply(file.path(res_dir_of(n), "nodes", sprintf("%s_n%d_r%03d_j%02d.rds", m, n, r, seq_len(p))), readRDS)
    s <- if (m == "TwoStep") rep(1, p) else vapply(res, `[[`, numeric(1), "sigma_jj")
    Braw <- lapply(0:q, function(h) { M <- matrix(0, p, p)
      for (j in seq_len(p)) M[j, -j] <- -s[j] * res[[j]]$beta[h * (p - 1) + seq_len(p - 1)]; M })
    B <- lapply(Braw, symm)
    G <- if (m == "TwoStep") t(vapply(res, `[[`, numeric(q + 1), "gamma")) else cbind(log(s), matrix(0, p, q))
    ev <- evaluate_fit(list(B = B, Gamma = G), pool, ds$X)
    E <- vapply(B, function(M) M[up] != 0, logical(sum(up)))
    cnt <- colSums(E[, -1])
    gn <- vapply(Braw[-1], function(M) sqrt(sum(M^2)), numeric(1))
    bl <- unlist(lapply(names(blocks), function(b) { cc <- blocks[[b]]
      setNames(c(sum(E[, cc, drop = FALSE] & Tm[, cc, drop = FALSE]),
                 sum(E[, cc, drop = FALSE] & !Tm[, cc, drop = FALSE])), paste0(c("TP_", "FP_"), b)) }))
    TP <- sum(E & Tm); FP <- sum(E & !Tm)
    ev <- c(ev, TP = TP, FP = FP, prec = if (TP + FP > 0) TP / (TP + FP) else NA,
            TPR_X2 = mean(cnt[act] >= 2), FPR_X2 = mean(cnt[!act] >= 2),
            FPR_X610 = mean(cnt[6:10] > 0), FPR_X11 = mean(cnt[11:q] > 0),
            nsel_noise = sum(cnt[11:q] > 0), AUC_X = auc(gn, act), bl,
            empty = sum(vapply(res, function(x) all(x$beta == 0), logical(1))),
            time_h = sum(vapply(res, `[[`, numeric(1), "time")) / 3600)
    rows[[length(rows) + 1]] <- data.frame(n = n, r = r, method = meths[k], t(ev), check.names = FALSE)
    if (m == "TwoStep") conv[[length(conv) + 1]] <- data.frame(n = n,
      conv = sum(vapply(res, `[[`, logical(1), "converged")), tot = p,
      iter = mean(vapply(res, `[[`, numeric(1), "n_iter")), maxit = max(vapply(res, `[[`, numeric(1), "n_iter")))
  }
  list(rows = do.call(rbind, rows), conv = do.call(rbind, conv))
}
jobs <- nr[order(nr$n, nr$r), ]
out <- parallel::mclapply(seq_len(nrow(jobs)), function(i) one_rep(jobs$n[i], jobs$r[i]),
                          mc.cores = max(1, parallel::detectCores()))
bad <- vapply(out, inherits, logical(1), "try-error"); if (any(bad)) stop(out[[which(bad)[1]]])
d <- do.call(rbind, lapply(out, `[[`, "rows")); conv <- do.call(rbind, lapply(out, `[[`, "conv"))
utils::write.csv(d, file.path(out_dir, "metrics.csv"), row.names = FALSE)

stat <- function(n, m, cr) { v <- d[d$n == n & d$method == m, cr]
  c(mean = mean(v, na.rm = TRUE), se = stats::sd(v, na.rm = TRUE) / sqrt(sum(!is.na(v)))) }
fmt <- function(ms, dg) sprintf(paste0("%.", dg, "f (%.", dg, "f)"), ms[1], ms[2])

make_table <- function(crit, labels, digits, better, caption, label, file, only = meths, size = "\\small") {
  lines <- c("\\begin{table}[H]", "\\centering", size,
             sprintf("\\caption{%s}", caption), sprintf("\\label{%s}", label),
             sprintf("\\begin{tabular}{ll%s}", paste(rep("c", length(crit)), collapse = "")),
             "\\toprule", paste("$n$ & Method &", paste(labels, collapse = " & "), "\\\\"), "\\midrule")
  for (n in ns) {
    S <- lapply(only, function(m) lapply(crit, function(cr) stat(n, m, cr)))
    for (i in seq_along(only)) {
      cells <- sapply(seq_along(crit), function(k) {
        if (crit[k] %in% c("TPR_G", "FPR_G") && only[i] != "TwoStep-DGGM") return("--")
        cell <- fmt(S[[i]][[k]], digits[k])
        if (better[k] == "none" || length(only) == 1) return(cell)
        mu <- round(sapply(S, function(s) s[[k]]["mean"]), digits[k])
        best <- if (better[k] == "high") max(mu) else min(mu)
        if (mu[i] == best) paste0("\\textbf{", cell, "}") else cell })
      lead <- if (i == 1) sprintf("\\multirow{%d}{*}{%d}", length(only), n) else ""
      lines <- c(lines, paste(lead, "&", only[i], "&", paste(cells, collapse = " & "), "\\\\"))
    }
    if (n != max(ns)) lines <- c(lines, "\\midrule")
  }
  writeLines(c(lines, "\\bottomrule", "\\end{tabular}", "\\end{table}"), file.path(out_dir, file))
}

d$FPR_B1000 <- d$FPR_B * 1000
make_table(c("TPR_B", "FPR_B1000", "prec"),
           c("TPR$_B$", "FPR$_B$ ($\\times10^{3}$)", "Precision"),
           c(3, 2, 3), c("high", "low", "high"),
           "Edge selection: mean (standard error) over the 100 replicates of the true and false positive rates of the nonzero terms $[\\hat B_h]_{jk}$, $j<k$, $h=0,\\dots,q$ (151 true, 123{,}574 null terms), and precision $=$ TP$/$(TP$+$FP), where TP and FP are the numbers of true and false nonzero terms. FPR$_B$ is multiplied by 1000. Best mean in bold.",
           "tab:selection", "tab_selection.tex")
make_table(c("TPR_X", "FPR_X"),
           c("TPR$_X$", "FPR$_X$"),
           c(2, 3), c("high", "low"),
           "Covariate selection over the 5 active (1--5) and 95 inactive (6--100) covariates: mean (standard error). A covariate $h$ is selected if at least one $[\\hat B_h]_{jk}\\neq0$. Best mean in bold.",
           "tab:covsel", "tab_covsel.tex")
make_table(c("FPR_X610", "FPR_X11", "FP_cov6_10", "FP_cov11_100"),
           c("FPR$_X$ (6--10)", "FPR$_X$ (11--100)", "FP (6--10)", "FP (11--100)"),
           c(2, 3, 1, 1), rep("low", 4),
           "False covariate selection split into the diagonal-only covariates 6--10 (which change $K_{jj}(u)$ but no edge) and the noise covariates 11--100: proportion of these covariates selected and number of false terms in their blocks; mean (standard error). Best mean in bold.",
           "tab:inactive", "tab_inactive.tex")
make_table(c("TP_B0", "FP_B0", "TP_cov1_5", "FP_cov1_5"),
           c("TP ($B_0$)", "FP ($B_0$)", "TP ($B_1$--$B_5$)", "FP ($B_1$--$B_5$)"),
           c(1, 1, 1, 1), c("high", "low", "high", "low"),
           sprintf("Selected terms in the population block $B_0$ (%d true, %d null terms) and in the blocks of the active covariates $B_1,\\dots,B_5$ (%d true, %d null terms): mean (standard error). Best mean in bold.",
                   sum(Tm[, 1]), sum(!Tm[, 1]), sum(Tm[, 2:6]), sum(!Tm[, 2:6])),
           "tab:blocks", "tab_blocks.tex")
make_table(c("err_B", "err_K_off", "err_K_diag", "err_K", "rel_err_K"),
           c("Err$(B)$", "Err$(\\Omega)_{\\mathrm{off}}$", "Err$(\\Omega)_{\\mathrm{diag}}$", "Err$(\\Omega)$", "RelErr$(\\Omega)$"),
           c(2, 2, 1, 1, 3), rep("low", 5),
           "Estimation error: mean (standard error) over replicates. Best mean in bold.",
           "tab:estimation", "tab_estimation.tex")
make_table(c("err_Gamma", "TPR_G", "FPR_G"), c("Err$(\\Gamma)$", "TPR$_\\Gamma$", "FPR$_\\Gamma$"),
           c(2, 3, 3), c("low", "none", "none"),
           "Diagonal coefficients: mean (standard error) over replicates. Lasso and RegGMM assume a constant diagonal ($\\hat\\gamma_j=(\\log\\hat\\sigma^{jj},0,\\dots,0)$) and select no diagonal covariate effects (--).",
           "tab:diagonal", "tab_diagonal.tex")

## paired TwoStep-DGGM - RegGMM differences
pl <- c("\\begin{table}[H]", "\\centering", "\\small",
        "\\caption{Paired comparison of TwoStep-DGGM with RegGMM on the same data: mean (standard error) over replicates of the difference TwoStep-DGGM $-$ RegGMM in the numbers of true and false positive terms, and the number of replicates in which TwoStep-DGGM has more / equal / fewer true positives and fewer false positives.}",
        "\\label{tab:paired}", "\\begin{tabular}{lcccc}", "\\toprule",
        "$n$ & $\\Delta$TP & $\\Delta$FP & TP: more / equal / fewer & FP: fewer \\\\", "\\midrule")
for (n in ns) {
  a <- d[d$n == n & d$method == "TwoStep-DGGM", ]; b <- d[d$n == n & d$method == "RegGMM", ]
  a <- a[order(a$r), ]; b <- b[order(b$r), ]
  dt <- a$TP - b$TP; df <- a$FP - b$FP
  pl <- c(pl, sprintf("%d & %s & %s & %d / %d / %d & %d of %d \\\\", n,
                      fmt(c(mean(dt), sd(dt) / sqrt(length(dt))), 1), fmt(c(mean(df), sd(df) / sqrt(length(df))), 1),
                      sum(dt > 0), sum(dt == 0), sum(dt < 0), sum(df < 0), length(df)))
}
writeLines(c(pl, "\\bottomrule", "\\end{tabular}", "\\end{table}"), file.path(out_dir, "tab_paired.tex"))

## computing time
tl <- c("\\begin{table}[H]", "\\centering", "\\small",
        "\\caption{Computing time per replicate: sum of the elapsed times of the 50 node-wise fits, in hours (one-core equivalent), mean (standard error), and wall-clock time of the whole run for each sample size (100 workers).}",
        "\\label{tab:time}", "\\begin{tabular}{lcccc}", "\\toprule",
        paste("$n$ &", paste(meths, collapse = " & "), "& Wall clock (h) \\\\"), "\\midrule")
for (n in ns) tl <- c(tl, paste(n, "&", paste(sapply(meths, function(m) fmt(stat(n, m, "time_h"), 2)), collapse = " & "), "&", sprintf("%.1f", wall_of[ns == n]), "\\\\"))
writeLines(c(tl, "\\bottomrule", "\\end{tabular}", "\\end{table}"), file.path(out_dir, "tab_time.tex"))

## convergence of TwoStep-DGGM
cl <- c("\\begin{table}[H]", "\\centering", "\\small",
        "\\caption{Convergence of TwoStep-DGGM over nodes and replicates: number of node-wise fits that met the stopping rule within 50 iterations, average and maximum number of iterations, and number of node-wise fits with no selected term (all methods).}",
        "\\label{tab:convergence}", "\\begin{tabular}{lcccccc}", "\\toprule",
        "& & & & \\multicolumn{3}{c}{Empty node fits} \\\\ \\cmidrule(lr){5-7}",
        "$n$ & Converged & Mean iter. & Max iter. & Lasso & RegGMM & TwoStep-DGGM \\\\", "\\midrule")
for (n in ns) { cc <- conv[conv$n == n, ]
  e <- sapply(meths, function(m) sum(d$empty[d$n == n & d$method == m]))
  cl <- c(cl, sprintf("%d & %d/%d & %.1f & %d & %d & %d & %d \\\\", n, sum(cc$conv), sum(cc$tot),
                      mean(cc$iter), max(cc$maxit), e[1], e[2], e[3])) }
writeLines(c(cl, "\\bottomrule", "\\end{tabular}", "\\end{table}"), file.path(out_dir, "tab_convergence.tex"))

## figure: boxplots over replicates
cols <- c("Lasso" = "#1b9e77", "RegGMM" = "#d95f02", "TwoStep-DGGM" = "#7570b3")
panels <- list(c("TPR_B", "TPR of B"), c("FPR_B", "FPR of B"), c("prec", "Precision of B"),
               c("FP_cov6_10", "False terms, covariates 6-10"), c("FPR_X", "FPR of X"),
               c("err_K_off", "Err(Omega), off-diagonal"))
grDevices::pdf(file.path(out_dir, "boxplots.pdf"), width = 10, height = 6.5)
op <- graphics::par(mfrow = c(2, 3), mar = c(4, 4, 2.5, 1))
for (pn in panels) {
  dd <- data.frame(value = d[[pn[1]]], g = factor(paste(d$n, d$method), levels = as.vector(t(outer(ns, meths, paste)))))
  at <- as.vector(t(outer((seq_along(ns) - 1) * 4, 1:3, `+`)))
  graphics::boxplot(value ~ g, data = dd, at = at, col = rep(cols, length(ns)), xaxt = "n",
                    xlab = "n", ylab = "", main = pn[2], cex = 0.6)
  graphics::axis(1, at = (seq_along(ns) - 1) * 4 + 2, labels = ns)
  if (pn[1] == "TPR_B") graphics::legend("topleft", meths, fill = cols, bty = "n", cex = 0.85)
}
graphics::par(op); grDevices::dev.off()

## numbers used in the text
ne <- sapply(pool$pms, function(m) sum(m[upper.tri(m)] != 0))
w <- unlist(lapply(pool$pms, function(m) { v <- m[upper.tri(m)]; abs(v[v != 0]) }))
Kd <- exp(cbind(1, pool$X[, pool$diag_idx]) %*% t(pool$nu)); mK <- colMeans(Kd)
sig <- sapply(pool$pms, function(B) { ix <- which(upper.tri(B) & B != 0, arr.ind = TRUE)
  stats::median(abs(B[ix]) / sqrt(mK[ix[, 1]] * mK[ix[, 2]])) })
binE <- intersect(seq_len(qe - 1), pool$bin_idx); binD <- intersect(pool$diag_idx, pool$bin_idx)
eff <- 1 / mean(sapply(seq_len(p), function(j) mean(Kd[, j]) * mean(1 / Kd[, j])))
writeLines(c(
  sprintf("\\newcommand{\\acceptrate}{%.3f}", pool$accept_rate),
  sprintf("\\newcommand{\\pooln}{%d}", nrow(pool$y)),
  sprintf("\\newcommand{\\poolseed}{%d}", as.integer(pool$seed)),
  sprintf("\\newcommand{\\bscale}{%g}", cfg$b_scale),
  sprintf("\\newcommand{\\edgesBzero}{%d}", ne[1]),
  sprintf("\\newcommand{\\edgesBu}{%s}", paste(ne[-1], collapse = ", ")),
  sprintf("\\newcommand{\\edgesBuTotal}{%d}", sum(ne[-1])),
  sprintf("\\newcommand{\\rangeweightzero}{%.3f--%.3f}", min(abs(pool$pms[[1]][pool$pms[[1]] != 0])), max(abs(pool$pms[[1]]))),
  sprintf("\\newcommand{\\rangeweightu}{%.3f--%.3f}", min(unlist(lapply(pool$pms[-1], function(m) abs(m[m != 0])))), max(unlist(lapply(pool$pms[-1], function(m) abs(m[m != 0]))))),
  sprintf("\\newcommand{\\sigzero}{%.3f}", sig[1]),
  sprintf("\\newcommand{\\sigu}{%s}", paste(sprintf("%.3f", sig[-1]), collapse = ", ")),
  sprintf("\\newcommand{\\binEff}{%s}", paste(binE, collapse = ", ")),
  sprintf("\\newcommand{\\binEffMeans}{%s}", paste(sprintf("%.2f", colMeans(pool$X[, binE, drop = FALSE])), collapse = ", ")),
  sprintf("\\newcommand{\\binDiag}{%s}", paste(binD, collapse = ", ")),
  sprintf("\\newcommand{\\binDiagMeans}{%s}", paste(sprintf("%.2f", colMeans(pool$X[, binD, drop = FALSE])), collapse = ", ")),
  sprintf("\\newcommand{\\sdlogK}{%.2f}", stats::median(apply(log(Kd), 2, stats::sd))),
  sprintf("\\newcommand{\\wlseff}{%.2f}", eff),
  sprintf("\\newcommand{\\walltime}{%s}", paste(sprintf("%.1f", wall_of), collapse = ", ")),
  sprintf("\\newcommand{\\nconvfail}{%d}", sum(conv$tot - conv$conv)),
  sprintf("\\newcommand{\\nrep}{%d}", nrep)),
  file.path(out_dir, "numbers.tex"))
saveRDS(list(d = d, conv = conv), file.path(out_dir, "metrics.rds"))
cat("tables and figure written to", out_dir, "\n")
