#' Method 2: RegGMM (Zhang & Li 2023, JASA) -- node-wise sparse group lasso,
#' CONSTANT diagonal.
#'
#' Same working model as the node-wise Lasso (lasso_nodewise.R):
#'   Y_j = sum_{k != j} sum_{h=0}^q beta_jkh u_h Y_k + e_j,  e_j ~ N(0, 1/sigma_jj),
#'   beta_jkh = -[B_h]_jk / sigma_jj,
#' but beta_j is estimated with the sparse group lasso penalty of Zhang & Li eq. (9):
#'   (1/2n)||Y_j - D_j beta_j||^2 + alpha*lambda*||beta_j||_1
#'                               + (1-alpha)*lambda*sum_{h=1}^q ||beta_j(h)||_2,
#' where beta_j(h) = (beta_jkh)_{k != j} is the block of covariate h. The population
#' block (h = 0) gets only the lasso part (no group penalty), as in Zhang & Li.
#' lambda is chosen by K-fold CV; alpha is fixed or chosen by CV from a grid.
#' Then, as in Zhang & Li:
#'   sigma_jj  = max(n - s_hat, n/2) / RSS,      [B_h]_jk = -sigma_jj * beta_jkh,
#' and the p node-wise fits are symmetrized with the min-magnitude rule, eq. (10).
#' (Zhang & Li also estimate a covariate-dependent mean; our data have mean zero,
#' so that step is omitted.)
#'
#' Requires the sparsegl package and node_design(), symmetrize_min() from
#' lasso_nodewise.R.


#' Sparse group lasso fit for one node.
#' @param alpha a single value or a grid (e.g. c(0.25, 0.5, 0.75)); with a grid,
#'   the (alpha, lambda) pair with the smallest CV error is used.
#' @return list(beta, sigma_jj, lambda, alpha, df)
reggmm_node <- function(y, X, j, alpha = 0.5, nfolds = 5, foldid = NULL,
                        lambda_rule = c("lambda.min", "lambda.1se"), ...) {
  lambda_rule <- match.arg(lambda_rule)
  D <- node_design(y, X, j)
  yj <- y[, j]
  p <- ncol(y); q <- ncol(X)
  groups <- rep(seq_len(q + 1), each = p - 1)
  pf_group <- c(0, rep(1, q))                 # no group penalty on the population block
  if (is.null(foldid)) foldid <- sample(rep_len(seq_len(nfolds), length(yj)))

  fits <- lapply(alpha, function(a) {
    tryCatch(
      sparsegl::cv.sparsegl(D, yj, group = groups, family = "gaussian",
                            asparse = a, pf_group = pf_group, intercept = FALSE,
                            foldid = foldid, ...),
      error = function(e) {                    # fallback if a zero group weight is refused
        pf <- pf_group; pf[1] <- 1e-3
        sparsegl::cv.sparsegl(D, yj, group = groups, family = "gaussian",
                              asparse = a, pf_group = pf, intercept = FALSE,
                              foldid = foldid, ...)
      })
  })
  best_cv <- vapply(fits, function(f) min(f$cvm), numeric(1))
  k <- which.min(best_cv)
  cvfit <- fits[[k]]

  beta <- as.numeric(stats::coef(cvfit, s = lambda_rule))
  if (length(beta) == ncol(D) + 1) beta <- beta[-1]   # drop the (zero) intercept
  s_hat <- sum(beta != 0)
  rss <- sum((yj - D %*% beta)^2)
  # residual df floored at n/2 (keeps sigma_jj positive when s_hat >= n)
  list(beta = beta, sigma_jj = max(length(yj) - s_hat, length(yj) / 2) / rss,
       lambda = cvfit[[lambda_rule]], alpha = alpha[k], df = s_hat)
}


#' RegGMM for all p nodes.
#' @param y n x p responses; X n x q covariates (e.g. from get_replicate()).
#' @param alpha lasso weight in the sparse group lasso (single value or grid).
#' @return same layout as lasso_nodewise(): B, B_raw, sigma_jj, Gamma, lambda,
#'   alpha, df (Gamma = (log sigma_jj, 0, ..., 0), constant diagonal).
reggmm <- function(y, X, alpha = 0.5, nfolds = 5, lambda_rule = "lambda.min",
                   verbose = TRUE, ...) {
  if (!requireNamespace("sparsegl", quietly = TRUE))
    stop("Package 'sparsegl' is required: install.packages('sparsegl')")
  y <- as.matrix(y); X <- as.matrix(X)
  n <- nrow(y); p <- ncol(y); q <- ncol(X)
  foldid <- sample(rep_len(seq_len(nfolds), n))
  B_raw <- replicate(q + 1, matrix(0, p, p), simplify = FALSE)
  sigma_jj <- lambda <- alpha_sel <- df <- numeric(p)

  for (j in seq_len(p)) {
    fit <- reggmm_node(y, X, j, alpha = alpha, foldid = foldid,
                       lambda_rule = lambda_rule, ...)
    for (h in seq_len(q + 1))
      B_raw[[h]][j, -j] <- -fit$sigma_jj * fit$beta[(h - 1) * (p - 1) + seq_len(p - 1)]
    sigma_jj[j] <- fit$sigma_jj; lambda[j] <- fit$lambda
    alpha_sel[j] <- fit$alpha; df[j] <- fit$df
    if (verbose) cat(sprintf("\rnode %d/%d", j, p))
  }
  if (verbose) cat("\n")

  list(B = lapply(B_raw, symmetrize_min), B_raw = B_raw, sigma_jj = sigma_jj,
       Gamma = cbind(log(sigma_jj), matrix(0, p, q)),
       lambda = lambda, alpha = alpha_sel, df = df)
}
