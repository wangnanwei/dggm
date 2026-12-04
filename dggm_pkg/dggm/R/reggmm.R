#' RegGMM for one node
#'
#' Sparse group lasso (sparsegl) of Y_j on \code{\link{node_design}}, no group penalty on the
#' population block.
#' @inheritParams lasso_node
#' @param alpha a single value or a grid (e.g. c(0.25, 0.5, 0.75)); with a grid,
#'   the (alpha, lambda) pair with the smallest CV error is used.
#' @param ... passed to \code{sparsegl::cv.sparsegl}.
#' @return list(beta, sigma_jj, lambda, alpha, df)
#' @export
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


#' RegGMM: node-wise sparse group lasso with a constant diagonal
#'
#' RegGMM of Zhang & Li (2023). Same working model as \code{\link{lasso_nodewise}}, but
#' beta_j is estimated with the sparse group lasso
#' (1/2n)||Y_j - D_j beta_j||^2 + alpha lambda ||beta_j||_1 +
#' (1 - alpha) lambda sum_{h>=1} ||beta_j(h)||_2, where beta_j(h) is the block of
#' covariate h; the population block (h = 0) gets only the lasso part. lambda is
#' chosen by K-fold CV; alpha is fixed or chosen by CV from a grid. Then
#' sigma_jj = max(n - s_hat, n/2) / RSS, [B_h]_jk = -sigma_jj beta_jkh, and the
#' estimates are symmetrised with \code{\link{symmetrize_min}}.
#' @inheritParams lasso_nodewise
#' @param alpha lasso weight in the sparse group lasso (single value or grid).
#'   The paper uses 0.25.
#' @param ... passed to \code{sparsegl::cv.sparsegl}.
#' @return a "dggm_fit" with the same layout as \code{\link{lasso_nodewise}}: B, B_raw,
#'   sigma_jj, Gamma = (log sigma_jj, 0, ..., 0), lambda, alpha, df.
#' @references Zhang, J. and Li, Y. (2023). High-dimensional Gaussian graphical
#'   regression models with covariates. JASA 118, 2088-2100.
#' @examples
#' \donttest{
#' set.seed(1)
#' g <- build_graph(p = 10, qe = 2)
#' pool <- sim_data(300, q = 5, pms = g$precisionmatrix, seed = 1, verbose = FALSE)
#' fit <- reggmm(pool$y, pool$X, alpha = 0.25, verbose = FALSE)
#' fit
#' }
#' @export
reggmm <- function(y, X, alpha = 0.5, nfolds = 5, lambda_rule = "lambda.min",
                   foldid = NULL, verbose = TRUE, ...) {
  if (!requireNamespace("sparsegl", quietly = TRUE))
    stop("Package 'sparsegl' is required: install.packages('sparsegl')")
  y <- as.matrix(y); X <- as.matrix(X)
  n <- nrow(y); p <- ncol(y); q <- ncol(X)
  if (is.null(foldid)) foldid <- sample(rep_len(seq_len(nfolds), n))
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

  new_fit(list(B = lapply(B_raw, symmetrize_min), B_raw = B_raw, sigma_jj = sigma_jj,
               Gamma = cbind(log(sigma_jj), matrix(0, p, q)),
               lambda = lambda, alpha = alpha_sel, df = df), method = "RegGMM")
}
