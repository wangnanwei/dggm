## =====================================================================
## Real data analysis: REMBRANDT GBM co-expression QTL data
##   n = 178 GBM patients, p = 73 KEGG glioma-pathway genes,
##   q = 120 covariates (118 local SNPs, dominant 0/1 coding; age; gender)
## Methods (same settings as the simulation studies):
##   RegGMM  (Zhang & Li 2023): node-wise sparse group lasso, constant diagonal
##   TwoStep (proposed):        covariate-dependent diagonal, two-step learning
##   alpha = 0.25, 5-fold CV, lambda.min; TwoStep re-tunes by CV in every iteration.
## Usage (from any folder):
##   Rscript run_gbm_analysis.R RegGMM [n_cores]
##   Rscript run_gbm_analysis.R TwoStep [n_cores]
## Output: realdata/results/fit_<method>.rds
## =====================================================================
args <- commandArgs(trailingOnly = TRUE)
method  <- if (length(args) >= 1) args[1] else "TwoStep"
n_cores <- if (length(args) >= 2) as.integer(args[2]) else max(1, parallel::detectCores() - 4)

root <- Sys.getenv("DGGM_ROOT", ".")
setwd(file.path(root, "dggm_code"))              # node_apply() workers source R/ from here
for (f in c("lasso_nodewise.R", "reggmm.R", "twostep_dggm.R")) source(file.path("R", f))

load(file.path(root, "realdata", "gbm_clean.RData"))   # Y_resid, Z, genes, ids

## responses: mean-removed (lasso on Z) and standardized expression, as in Kim & Zhang
y <- as.matrix(Y_resid)
## covariates: SNPs 0/1 (0 = homozygous major); gender 0/1 (1 = female);
## age centered and scaled, so u = 0 is a male, homozygous-major patient of average age
X <- as.matrix(Z)
X[, "age"] <- (X[, "age"] - mean(X[, "age"])) / sd(X[, "age"])
cat(sprintf("%s: n = %d, p = %d, q = %d\n", method, nrow(y), ncol(y), ncol(X)))

out_dir <- file.path(root, "realdata", "results")
dir.create(out_dir, showWarnings = FALSE)
log_file <- file.path(out_dir, sprintf("log_%s.txt", method))
cat(format(Sys.time()), "start", method, "cores", n_cores, "\n", file = log_file)

## RegGMM over nodes in parallel: identical to reggmm() (same reggmm_node, same folds,
## same assembly), only the node loop runs on a PSOCK cluster
reggmm_parallel <- function(y, X, alpha = 0.25, nfolds = 5, lambda_rule = "lambda.min",
                            n_cores = 1) {
  n <- nrow(y); p <- ncol(y); q <- ncol(X)
  foldid <- sample(rep_len(seq_len(nfolds), n))       # same draw as inside reggmm()
  one <- function(j, y, X, alpha, foldid, lambda_rule)
    reggmm_node(y, X, j, alpha = alpha, foldid = foldid, lambda_rule = lambda_rule)
  res <- node_apply(seq_len(p), one, n_cores = n_cores,
                    files = file.path("R", c("lasso_nodewise.R", "reggmm.R")),
                    y = y, X = X, alpha = alpha, foldid = foldid, lambda_rule = lambda_rule)
  B_raw <- replicate(q + 1, matrix(0, p, p), simplify = FALSE)
  for (j in seq_len(p)) for (h in seq_len(q + 1))
    B_raw[[h]][j, -j] <- -res[[j]]$sigma_jj * res[[j]]$beta[(h - 1) * (p - 1) + seq_len(p - 1)]
  sigma_jj <- vapply(res, `[[`, numeric(1), "sigma_jj")
  list(B = lapply(B_raw, symmetrize_min), B_raw = B_raw, sigma_jj = sigma_jj,
       Gamma = cbind(log(sigma_jj), matrix(0, p, q)),
       lambda = vapply(res, `[[`, numeric(1), "lambda"),
       alpha = vapply(res, `[[`, numeric(1), "alpha"), df = vapply(res, `[[`, numeric(1), "df"))
}

set.seed(1)                                       # same fold assignment for both methods
t0 <- proc.time()[["elapsed"]]
fit <- switch(method,
  RegGMM  = reggmm_parallel(y, X, alpha = 0.25, n_cores = n_cores),
  TwoStep = twostep_dggm(y, X, alpha = 0.25, cv_all = TRUE, n_cores = n_cores),
  stop("method must be RegGMM or TwoStep"))
fit$method <- method
fit$time_sec <- proc.time()[["elapsed"]] - t0
fit$genes <- colnames(y); fit$covariates <- colnames(X)
fit$age_center <- mean(Z[, "age"]); fit$age_scale <- sd(Z[, "age"])

saveRDS(fit, file.path(out_dir, sprintf("fit_%s.rds", method)))
cat(format(Sys.time()), sprintf("done in %.1f min\n", fit$time_sec / 60), file = log_file, append = TRUE)
cat(sprintf("done in %.1f min\n", fit$time_sec / 60))
