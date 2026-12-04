#' Simulation designs of the paper
#'
#' Settings of simulation studies 12 and 14 (p = 50 nodes, q = 100
#' covariates, graph and data from seed 2031).
#' * Study 12: qe = 6; covariates 1-5 change the edges only (B_1..B_5 x 2),
#'   6-10 the diagonal only, K_jj(u) = exp(0.8 + sum_{h=6}^{10} nu_jh u_h),
#'   nu_jh = +/-U(0.4, 0.8); a random half of the covariates is binary.
#' * Study 14: qe = 11; covariates 1-5 change the edges, 6-10 the edges and the
#'   diagonal, 11-15 the diagonal (B_0 and B_1..B_10 x 1.5),
#'   K_jj(u) = exp(0.6 + sum_{h=6}^{15} nu_jh u_h), nu_jh = +/-U(0.25, 0.5);
#'   binary covariates 1, 3, 6, 8, 11, 13, 17 and the even numbers 16-100.
#' In all studies RegGMM and TwoStep-DGGM use alpha = 0.25, 5-fold CV with
#' lambda at the CV minimum, and TwoStep-DGGM re-tunes by CV in every iteration.
#' @param study 12 or 14.
#' @return list of settings.
#' @export
paper_design <- function(study = c(12, 14)) {
  study <- as.character(study[1])
  base <- list(seed = 2031, p = 50, q = 100, nfolds = 5, alpha = 0.25,
               lambda_rule = "lambda.min", cv_all = TRUE)
  d <- switch(study,
    "12" = list(qe = 6, diag_idx = 6:10, nu_intercept = 0.8, nu_range = c(0.4, 0.8),
                bin_idx = NULL, b_scale = 2, b0_scale = 1, pool_rows = 10000),
    "14" = list(qe = 11, diag_idx = 6:15, nu_intercept = 0.6, nu_range = c(0.25, 0.5),
                bin_idx = c(1, 3, 6, 8, 11, 13, 17, seq(16, 100, 2)),
                b_scale = 1.5, b0_scale = 1.5, pool_rows = 30000),
    stop("study must be 12 or 14"))
  c(list(study = as.integer(study)), base, d)
}

#' Data pool of a simulation study of the paper
#'
#' Rebuilds the true model and the data pool of study 12 or 14 exactly as
#' the simulation scripts do: \code{set.seed(2031)}, \code{\link{build_graph}}, scaling of
#' B_0 and B_1, ..., B_{qe-1} (diagonals kept), then \code{\link{sim_data}} with seed 2031.
#' The pool is generated sequentially, so row k is the same whatever \code{rows};
#' replicate r of size n is \code{get_replicate(pool, n, r)}, rows (r-1)n+1, ..., rn.
#' @param study 12 or 14.
#' @param rows number of rows; default the pool size used in the paper
#'   (10000 for study 12, 30000 for study 14). Use at least n x (number of replicates).
#' @param verbose show a progress bar.
#' @return a pool (class "dggm_data_hetero"), see \code{\link{sim_data}}.
#' @examples
#' \donttest{
#' pool <- paper_pool(12, rows = 1000)
#' ds <- get_replicate(pool, n = 500, r = 1)
#' }
#' @export
paper_pool <- function(study = 12, rows = NULL, verbose = FALSE) {
  d <- paper_design(study)
  if (is.null(rows)) rows <- d$pool_rows
  set.seed(d$seed)
  graph <- build_graph(p = d$p, qe = d$qe)
  for (h in seq_len(d$qe)) {                 # scale B_0 and B_1.., keep diagonals
    dg <- diag(graph$precisionmatrix[[h]])
    graph$precisionmatrix[[h]] <- graph$precisionmatrix[[h]] * (if (h == 1) d$b0_scale else d$b_scale)
    diag(graph$precisionmatrix[[h]]) <- dg
  }
  pool <- sim_data(rows, q = d$q, pms = graph$precisionmatrix, seed = d$seed,
                   verbose = verbose, diag_idx = d$diag_idx,
                   nu_intercept = d$nu_intercept, nu_range = d$nu_range,
                   bin_idx = d$bin_idx)
  pool$graph_seed <- d$seed
  pool
}

#' CV folds of the paper
#'
#' Fold ids used for replicate r of sample size n in the simulations:
#' \code{set.seed(1000 n + r); sample(rep_len(seq_len(nfolds), n))}.
#' @param n sample size.
#' @param r replicate.
#' @param nfolds number of folds.
#' @return integer vector of length n.
#' @export
paper_foldid <- function(n, r, nfolds = 5) {
  set.seed(1000 * n + r)
  sample(rep_len(seq_len(nfolds), n))
}

#' Fit the three methods to one replicate as in the paper
#'
#' Fits Lasso, RegGMM and TwoStep-DGGM with the settings of the paper
#' (\code{\link{paper_foldid}} folds, alpha = 0.25, lambda at the CV minimum,
#' \code{cv_all = TRUE} for TwoStep-DGGM) and evaluates them with \code{\link{evaluate_fit}}.
#' The fits equal those of the simulation scripts for the same replicate.
#' @param pool a pool from \code{\link{paper_pool}}.
#' @param n sample size.
#' @param r replicate.
#' @param methods subset of c("Lasso", "RegGMM", "TwoStep-DGGM").
#' @param n_cores cores for TwoStep-DGGM.
#' @param verbose print progress.
#' @return list(fits = named list of "dggm_fit", results = matrix of criteria
#'   (rows) by method (columns), including the elapsed time in seconds).
#' @export
paper_fit <- function(pool, n, r, methods = c("Lasso", "RegGMM", "TwoStep-DGGM"),
                      n_cores = 1, verbose = TRUE) {
  methods <- match.arg(methods, several.ok = TRUE)
  ds <- get_replicate(pool, n = n, r = r)
  foldid <- paper_foldid(n, r)
  fits <- list(); times <- c()
  for (m in methods) {
    if (verbose) message(m, " ...")
    t0 <- proc.time()[["elapsed"]]
    fits[[m]] <- switch(m,
      "Lasso" = lasso_nodewise(ds$y, ds$X, foldid = foldid, verbose = FALSE),
      "RegGMM" = reggmm(ds$y, ds$X, alpha = 0.25, foldid = foldid, verbose = FALSE),
      "TwoStep-DGGM" = twostep_dggm(ds$y, ds$X, alpha = 0.25, foldid = foldid,
                                    cv_all = TRUE, n_cores = n_cores, verbose = FALSE))
    times[m] <- proc.time()[["elapsed"]] - t0
  }
  res <- sapply(fits, function(f) evaluate_fit(f, pool = pool, X = ds$X))
  list(fits = fits, results = rbind(res, time_sec = times[colnames(res)]))
}
