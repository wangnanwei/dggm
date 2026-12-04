## =====================================================================
## Report for the 5-replicate Scenario 2 pilot produced by
##   studies/study14/run_sim14_rep5.R
##
## Reads the assembled replicates in results/sim14_n{1000,2000}_rep5_results/
## and writes results/report14_rep5/ :
##   metrics.csv       one row per (n, replicate, method, criterion)
##   summary.csv       mean, SE, number of replicates for every criterion
##   summary.txt       the same table in plain text
##   tab_main.tex      LaTeX table, mean (SE), selection + estimation criteria
##   tab_convergence.tex
##   boxplots.pdf      per-sample-size boxplots of the main criteria
##
## Usage (from the dggm_code folder):  Rscript reports/make_report14_rep5.R
## =====================================================================

for (d_ in c(".", "..", file.path("..", ".."))) if (file.exists(file.path(d_, "R", "sim_data.R"))) { setwd(d_); break }
if (!file.exists(file.path("R", "sim_data.R")))
  stop("Set the working directory to the dggm_code folder.")

ns       <- c(1000, 2000)
n_rep    <- 5L
res_dir  <- function(n) file.path("results", sprintf("sim14_n%d_rep5_results", n))
out_dir  <- file.path("results", "report14_rep5")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

meths <- c("Lasso", "RegGMM", "TwoStep-DGGM")
crit_main <- c("TPR_B", "FPR_B", "TPR_X", "FPR_X",
               "err_B", "err_K_off", "err_K_diag", "err_Gamma",
               "TPR_G", "FPR_G", "err_K", "rel_err_K")

rows <- list(); conv <- list()
for (n in ns) {
  for (r in seq_len(n_rep)) {
    f <- file.path(res_dir(n), sprintf("n%d_r%03d.rds", n, r))
    if (!file.exists(f)) { warning("missing ", f); next }
    x <- readRDS(f)
    M <- x$results
    for (m in colnames(M)) {
      v <- as.numeric(M[, m]); names(v) <- rownames(M)
      rows[[length(rows) + 1]] <- data.frame(n = n, r = r, method = m,
                                             criterion = names(v), value = v,
                                             check.names = FALSE)
    }
    if (!is.null(x$twostep)) {
      cv <- as.logical(x$twostep$converged)
      it <- as.numeric(x$twostep$n_iter)
      conv[[length(conv) + 1]] <- data.frame(n = n, r = r,
                                             converged = sum(cv), total = length(cv),
                                             mean_iter = mean(it), max_iter = max(it))
    }
  }
}
if (!length(rows)) stop("No replicate results found. Run studies/study14/run_sim14_rep5.R first.")
d <- do.call(rbind, rows)
conv <- if (length(conv)) do.call(rbind, conv) else NULL
utils::write.csv(d, file.path(out_dir, "metrics.csv"), row.names = FALSE)

## ---- mean (SE) over the 5 replicates ----
d$FPR_B1000 <- NA_real_
ix <- d$criterion == "FPR_B"; d$FPR_B1000[ix] <- d$value[ix] * 1000
d$time_min  <- NA_real_
ix <- d$criterion == "time_sec"; d$time_min[ix] <- d$value[ix] / 60

summ <- aggregate(value ~ n + method + criterion, data = d,
                  FUN = function(v) c(mean = mean(v, na.rm = TRUE),
                                      se = stats::sd(v, na.rm = TRUE) / sqrt(sum(!is.na(v))),
                                      reps = sum(!is.na(v))))
summ <- do.call(data.frame, summ)
utils::write.csv(summ, file.path(out_dir, "summary.csv"), row.names = FALSE)

cell <- function(n, m, cr, dg = 3, scale = 1) {
  v <- d[d$n == n & d$method == m & d$criterion == cr, "value"] * scale
  if (!length(v)) return("--")
  sprintf(paste0("%.", dg, "f (%.", dg, "f)"), mean(v, na.rm = TRUE),
          stats::sd(v, na.rm = TRUE) / sqrt(sum(!is.na(v))))
}

sel  <- c("TPR_B", "FPR_B", "TPR_X", "FPR_X")
lab  <- c("TPR$_B$", "FPR$_B$ ($\\times10^{3}$)", "TPR$_X$", "FPR$_X$")
dg   <- c(3, 2, 3, 3)
sc   <- c(1, 1000, 1, 1)
est  <- c("err_B", "err_K_off", "err_K_diag", "err_Gamma", "err_K", "rel_err_K")
lab2 <- c("Err($B$)", "Err($K$)$_{\\rm off}$", "Err($K$)$_{\\rm diag}$",
          "Err($\\Gamma$)", "Err($K$)", "Rel.Err($K$)")
dg2  <- c(2, 2, 2, 2, 2, 3)

make_tab <- function(criteria, labels, digits, scales, caption, label, file) {
  L <- c("\\begin{table}[H]", "\\centering", "\\small",
         sprintf("\\caption{%s}", caption), sprintf("\\label{%s}", label),
         paste0("\\begin{tabular}{ll", paste(rep("c", length(criteria)), collapse = ""), "}"),
         "\\toprule", paste("$n$ & Method &", paste(labels, collapse = " & "), "\\\\"), "\\midrule")
  for (n in ns) {
    for (i in seq_along(meths)) {
      cells <- vapply(seq_along(criteria), function(k)
        cell(n, meths[i], criteria[k], digits[k], scales[k]), character(1))
      lead <- if (i == 1) sprintf("\\multirow{%d}{*}{%d}", length(meths), n) else ""
      L <- c(L, paste(lead, "&", meths[i], "&", paste(cells, collapse = " & "), "\\\\"))
    }
    if (n != max(ns)) L <- c(L, "\\midrule")
  }
  writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"), file.path(out_dir, file))
}

make_tab(sel, lab, dg, sc,
         sprintf("Scenario 2 pilot, $p=50$, $q=100$, mean (standard error) over %d replicates. Edge and covariate selection.", n_rep),
         "tab:rep5_selection", "tab_selection.tex")
make_tab(est, lab2, dg2, rep(1, length(est)),
         sprintf("Scenario 2 pilot, $p=50$, $q=100$, mean (standard error) over %d replicates. Estimation errors.", n_rep),
         "tab:rep5_estimation", "tab_estimation.tex")

## ---- convergence table ----
if (!is.null(conv)) {
  L <- c("\\begin{table}[H]", "\\centering", "\\small",
         "\\caption{TwoStep-DGGM convergence in the 5-replicate pilot: node-wise fits meeting the stopping rule, and iterations.}",
         "\\label{tab:rep5_conv}", "\\begin{tabular}{lcccc}", "\\toprule",
         "$n$ & Converged / fits & Mean iter. & Max iter. & TwoStep core-h / rep \\\\", "\\midrule")
  for (n in ns) {
    cc <- conv[conv$n == n, ]
    tt <- d$value[d$n == n & d$method == "TwoStep-DGGM" & d$criterion == "time_sec"]
    core_h <- if (length(tt)) mean(tt) / 3600 else NA_real_
    L <- c(L, sprintf("%d & %d/%d & %.1f & %d & %s \\\\", n, sum(cc$converged), sum(cc$total),
                      mean(cc$mean_iter), max(cc$max_iter),
                      if (is.na(core_h)) "--" else sprintf("%.1f", core_h)))
  }
  writeLines(c(L, "\\bottomrule", "\\end{tabular}", "\\end{table}"),
             file.path(out_dir, "tab_convergence.tex"))
}

## ---- plain text summary ----
src <- file.path(res_dir(ns[1]), "SOURCE.txt")
provenance <- if (file.exists(src)) {
  "Source: replicates 1-5 of the completed 100-replicate server run (same pool, seeds and CV folds); not recomputed locally."
} else {
  "Source: freshly computed by studies/study14/run_sim14_rep5.R."
}
txt <- c(sprintf("Scenario 2 pilot: p = 50, q = 100, %d replicates", n_rep),
         "Values are mean (SE).", provenance, "")
for (n in ns) {
  txt <- c(txt, sprintf("--- n = %d ---", n),
           sprintf("%-14s %10s %10s %10s %10s %10s %10s",
                   "Method", "TPR_B", "FPR_B*1e3", "TPR_X", "err_B", "err_K", "err_Gamma"))
  for (m in meths)
    txt <- c(txt, sprintf("%-14s %10s %10s %10s %10s %10s %10s", m,
                          cell(n, m, "TPR_B", 3), cell(n, m, "FPR_B", 2, 1000),
                          cell(n, m, "TPR_X", 3), cell(n, m, "err_B", 2),
                          cell(n, m, "err_K", 2), cell(n, m, "err_Gamma", 2)))
  if (!is.null(conv)) {
    cc <- conv[conv$n == n, ]
    txt <- c(txt, sprintf("TwoStep convergence: %d/%d node fits; mean iter %.1f; max iter %d",
                          sum(cc$converged), sum(cc$total), mean(cc$mean_iter), max(cc$max_iter)))
  }
  txt <- c(txt, "")
}
writeLines(txt, file.path(out_dir, "summary.txt"))
cat(paste(txt, collapse = "\n"), "\n")

## ---- boxplots ----
grDevices::pdf(file.path(out_dir, "boxplots.pdf"), width = 9, height = 6)
for (cr in c("TPR_B", "FPR_B", "err_B", "err_K", "err_Gamma")) {
  v <- d[d$criterion == cr, ]
  if (!nrow(v)) next
  v$grp <- factor(paste0("n=", v$n, "\n", v$method),
                  levels = unlist(lapply(ns, function(nn) paste0("n=", nn, "\n", meths))))
  graphics::par(mar = c(6, 5, 2, 1))
  graphics::boxplot(value ~ grp, data = v,
                    main = sprintf("%s (%d replicates)", cr, n_rep),
                    xlab = "", ylab = cr, las = 2, cex.axis = 0.7)
  if (length(ns) > 1)
    graphics::abline(v = seq(length(meths) + 0.5, by = length(meths), length.out = length(ns) - 1),
                     lty = 3, col = "grey")
}
grDevices::dev.off()

cat("\nReport written to", normalizePath(out_dir), "\n")
