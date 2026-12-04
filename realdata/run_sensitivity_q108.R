## =====================================================================
## Rare-variant sensitivity analysis: exclude the SNPs with < 10 carriers
## (12 SNPs), leaving q = 108 covariates (106 SNPs + age + gender).
##
## The whole pipeline is rerun on the reduced covariate set: the mean model
## (multi-response lasso, seed 1) is refitted, the residuals are standardised,
## and RegGMM / TwoStep are fitted with exactly the settings of the main
## analysis (alpha = 0.25, 5-fold CV from set.seed(1), lambda.min, AND rule,
## TwoStep cv_all = TRUE).
##
## Usage (from any folder):
##   Rscript run_sensitivity_q108.R RegGMM [n_cores]
##   Rscript run_sensitivity_q108.R TwoStep [n_cores]
##   Rscript run_sensitivity_q108.R TwoStep 1 test     # one node, no saving
## Output: realdata/results/sens_q108/
##   data_q108.rds                 reduced Y, X and the list of dropped SNPs
##   nodes_<method>/jXX.rds        one file per node (restart skips finished nodes)
##   fit_<method>_q108.rds         assembled fit
## =====================================================================
args <- commandArgs(trailingOnly = TRUE)
method  <- if (length(args) >= 1) args[1] else "TwoStep"
n_cores <- if (length(args) >= 2) as.integer(args[2]) else max(1, parallel::detectCores() - 4)
test    <- length(args) >= 3 && args[3] == "test"
stopifnot(method %in% c("RegGMM", "TwoStep"))

root <- Sys.getenv("DGGM_ROOT", ".")
setwd(file.path(root, "dggm_code"))              # node workers source R/ from here
for (f in c("lasso_nodewise.R", "reggmm.R", "twostep_dggm.R")) source(file.path("R", f))
load(file.path(root, "realdata", "gbm_clean.RData"))

out_dir <- file.path(root, "realdata", "results", "sens_q108")
dir.create(out_dir, showWarnings = FALSE)
data_file <- file.path(out_dir, "data_q108.rds")

## ---- reduced covariate set: drop SNPs with < 10 carriers ----
carriers <- colSums(Z[, 1:118])
rare <- names(carriers)[carriers < 10]
keep <- setdiff(colnames(Z), rare)               # keeps the original order
stopifnot(length(rare) == 12, length(keep) == 108)
Z <- Z[, keep, drop = FALSE]

if (file.exists(data_file)) {
  dd <- readRDS(data_file)
  y <- dd$y; X <- dd$X
} else {
  ## mean removal with the reduced covariate set (same recipe as prepare_gbm_data.R)
  set.seed(1)
  cvfit <- glmnet::cv.glmnet(x = Z, y = Y_raw, family = "mgaussian")
  mfit  <- glmnet::glmnet(x = Z, y = Y_raw, family = "mgaussian", lambda = cvfit$lambda.min)
  pred  <- predict(mfit, newx = Z)[, , 1]
  Y_resid_q108 <- scale(Y_raw - pred)
  y <- as.matrix(Y_resid_q108)
  X <- as.matrix(Z)
  X[, "age"] <- (X[, "age"] - mean(X[, "age"])) / sd(X[, "age"])
  saveRDS(list(y = y, X = X, Y_raw = Y_raw, Z = Z, rare = rare, keep = keep,
               lambda_mean = cvfit$lambda.min), data_file)
}
n <- nrow(y); p <- ncol(y); q <- ncol(X)
cat(sprintf("%s q=108: n = %d, p = %d, q = %d; dropped %d rare SNPs\n",
            method, n, p, q, length(rare)))

set.seed(1)
foldid <- sample(rep_len(seq_len(5), n))         # same folds as the main analysis

node_dir <- if (test) file.path(out_dir, "nodes_test") else file.path(out_dir, paste0("nodes_", method))
dir.create(node_dir, showWarnings = FALSE)
node_file <- function(j) file.path(node_dir, sprintf("j%02d.rds", j))
todo <- if (test) 1L else setdiff(seq_len(p), which(file.exists(vapply(seq_len(p), node_file, ""))))
cat(length(todo), "node(s) to fit on", n_cores, "core(s)\n")

job <- function(j) {
  f <- node_file(j)
  if (file.exists(f)) return(invisible(NULL))
  t0 <- proc.time()[["elapsed"]]
  fit <- if (method == "RegGMM")
    reggmm_node(y, X, j, alpha = 0.25, foldid = foldid, lambda_rule = "lambda.min")
  else
    twostep_dggm_node(y, X, j, alpha = 0.25, foldid = foldid, cv_all = TRUE,
                      lambda_rule = "lambda.min")
  fit$time <- proc.time()[["elapsed"]] - t0
  if (!test) saveRDS(fit, f) else
    cat(sprintf("node %d: %d nonzero beta, %s, %.1f s\n", j, sum(fit$beta != 0),
                if (method == "TwoStep") sprintf("%d iterations", fit$n_iter) else
                  sprintf("df = %d", sum(fit$beta != 0)), fit$time))
  invisible(NULL)
}

files <- file.path("R", c("lasso_nodewise.R", "reggmm.R", "twostep_dggm.R"))
if (length(todo)) {
  if (n_cores <= 1) {
    for (j in todo) job(j)
  } else {
    cl <- parallel::makeCluster(n_cores, setup_strategy = "sequential")
    parallel::clusterCall(cl, function(wd, files) {
      setwd(wd); for (f in files) source(f)
      if (requireNamespace("RhpcBLASctl", quietly = TRUE)) RhpcBLASctl::blas_set_num_threads(1)
      NULL }, getwd(), files)
    parallel::clusterExport(cl, c("y", "X", "foldid", "method", "test", "node_dir", "node_file", "job"),
                            envir = environment())
    parallel::parLapplyLB(cl, todo, job, chunk.size = 1)
    parallel::stopCluster(cl)
  }
}

if (test) quit(save = "no")

## ---- assemble ----
miss <- !file.exists(vapply(seq_len(p), node_file, ""))
if (any(miss)) stop(sprintf("%d node fits missing; run again to continue", sum(miss)))
res <- lapply(seq_len(p), function(j) readRDS(node_file(j)))
B_raw <- replicate(q + 1, matrix(0, p, p), simplify = FALSE)
for (j in seq_len(p)) {
  s <- if (method == "TwoStep") 1 else res[[j]]$sigma_jj
  for (h in seq_len(q + 1))
    B_raw[[h]][j, -j] <- -s * res[[j]]$beta[(h - 1) * (p - 1) + seq_len(p - 1)]
}
get <- function(nm) vapply(res, function(x) as.numeric(x[[nm]]), numeric(1))
fit <- if (method == "TwoStep") {
  list(B = lapply(B_raw, symmetrize_min), B_raw = B_raw,
       Gamma = t(vapply(res, `[[`, numeric(q + 1), "gamma")),
       lambda = get("lambda"), lambda3 = get("lambda3"), alpha = get("alpha"),
       n_iter = get("n_iter"), converged = as.logical(get("converged")),
       time_sec = sum(get("time")))
} else {
  sig <- get("sigma_jj")
  list(B = lapply(B_raw, symmetrize_min), B_raw = B_raw, sigma_jj = sig,
       Gamma = cbind(log(sig), matrix(0, p, q)), lambda = get("lambda"),
       alpha = get("alpha"), df = get("df"), time_sec = sum(get("time")))
}
fit$method <- method
fit$genes <- colnames(y); fit$covariates <- colnames(X)
fit$rare_dropped <- rare
saveRDS(fit, file.path(out_dir, sprintf("fit_%s_q108.rds", method)))
cat(sprintf("%s done: %.1f core-minutes; saved %s\n", method, fit$time_sec / 60,
            file.path(out_dir, sprintf("fit_%s_q108.rds", method))))
