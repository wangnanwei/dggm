#' Node-wise design matrix
#'
#' Design matrix of node j, D_j = (Y_-j, Y_-j * u_1, ..., Y_-j * u_q), an
#' n x (p-1)(q+1) matrix; column block h+1 (h = 0, ..., q) holds Y_-j * u_h.
#' @param y n x p response matrix.
#' @param X n x q covariate matrix.
#' @param j node.
#' @return n x (p-1)(q+1) matrix.
#' @export
node_design <- function(y, X, j) {
  Ymj <- y[, -j, drop = FALSE]
  pm1 <- ncol(Ymj); q <- ncol(X)
  D <- matrix(0, nrow(y), pm1 * (q + 1))
  D[, seq_len(pm1)] <- Ymj
  for (h in seq_len(q)) D[, h * pm1 + seq_len(pm1)] <- Ymj * X[, h]
  D
}


#' Node-wise lasso for one node
#'
#' Lasso (glmnet, K-fold CV, no intercept) of Y_j on \code{\link{node_design}}.
#' @inheritParams node_design
#' @param nfolds number of CV folds (ignored when \code{foldid} is given).
#' @param foldid optional vector of fold ids (length n).
#' @param lambda_rule \code{"lambda.min"} (CV minimum) or \code{"lambda.1se"}.
#' @param ... passed to \code{\link[glmnet]{cv.glmnet}}.
#' @return list(beta = (p-1)(q+1) coefficients, sigma_jj, lambda, df).
#' @export
lasso_node <- function(y, X, j, nfolds = 5, foldid = NULL,
                       lambda_rule = c("lambda.min", "lambda.1se"), ...) {
  lambda_rule <- match.arg(lambda_rule)
  D <- node_design(y, X, j)
  yj <- y[, j]
  cvfit <- glmnet::cv.glmnet(D, yj, alpha = 1, intercept = FALSE,
                             nfolds = nfolds, foldid = foldid, ...)
  beta <- as.numeric(stats::coef(cvfit, s = lambda_rule))[-1]   # drop the (zero) intercept
  s_hat <- sum(beta != 0)
  rss <- sum((yj - D %*% beta)^2)
  # 1 / residual variance, RSS / (n - s_hat); the degrees of freedom are floored at n/2
  # so the estimate stays positive and finite when s_hat approaches or exceeds n
  sigma_jj <- max(length(yj) - s_hat, length(yj) / 2) / rss
  list(beta = beta, sigma_jj = sigma_jj, lambda = cvfit[[lambda_rule]], df = s_hat)
}


#' Node-wise lasso with a constant diagonal
#'
#' Working model: K_jj(u) = sigma_jj (constant) and K_jk(u) = sum_h [B_h]_jk u_h.
#' For each node j, a lasso (glmnet, K-fold CV) of Y_j on
#' D_j = (Y_-j, Y_-j u_1, ..., Y_-j u_q) without intercept; sigma_jj is estimated
#' from the residuals, 1 / sigma_jj = RSS / max(n - s_hat, n/2), and
#' [B_h]_jk = -sigma_jj beta_jkh. The p node-wise estimates are symmetrised with
#' the min-magnitude (AND) rule of Zhang & Li (2023, eq. 10).
#' @param y n x p responses.
#' @param X n x q covariates.
#' @param nfolds CV folds (the same folds are used for every node).
#' @param lambda_rule "lambda.min" (default) or "lambda.1se".
#' @param foldid optional fold ids (length n), shared by all nodes; by default
#'   drawn with \code{sample(rep_len(seq_len(nfolds), n))}.
#' @param verbose print progress.
#' @param ... passed to \code{\link[glmnet]{cv.glmnet}}.
#' @return an object of class "dggm_fit", a list with
#'   B        : list of q+1 symmetric p x p matrices, B[[h+1]] = estimate of [B_h]
#'              (zero diagonal), after the min-magnitude symmetrization
#'   B_raw    : the same before symmetrization (row j = node-j regression)
#'   sigma_jj : length-p vector, estimated constant diagonal of K
#'   Gamma    : p x (q+1), log(sigma_jj) in column 1, zeros elsewhere
#'              (same layout as the diagonal coefficients of the proposed model)
#'   lambda, df : chosen lambda and number of nonzero coefficients per node
#' @examples
#' set.seed(1)
#' g <- build_graph(p = 10, qe = 2)
#' pool <- sim_data(300, q = 5, pms = g$precisionmatrix, seed = 1, verbose = FALSE)
#' fit <- lasso_nodewise(pool$y, pool$X, verbose = FALSE)
#' fit
#' @export
lasso_nodewise <- function(y, X, nfolds = 5, lambda_rule = "lambda.min",
                           foldid = NULL, verbose = TRUE, ...) {
  y <- as.matrix(y); X <- as.matrix(X)
  n <- nrow(y); p <- ncol(y); q <- ncol(X)
  if (is.null(foldid)) foldid <- sample(rep_len(seq_len(nfolds), n))
  B_raw <- replicate(q + 1, matrix(0, p, p), simplify = FALSE)
  sigma_jj <- lambda <- df <- numeric(p)

  for (j in seq_len(p)) {
    fit <- lasso_node(y, X, j, foldid = foldid, lambda_rule = lambda_rule, ...)
    for (h in seq_len(q + 1))
      B_raw[[h]][j, -j] <- -fit$sigma_jj * fit$beta[(h - 1) * (p - 1) + seq_len(p - 1)]
    sigma_jj[j] <- fit$sigma_jj; lambda[j] <- fit$lambda; df[j] <- fit$df
    if (verbose) cat(sprintf("\rnode %d/%d", j, p))
  }
  if (verbose) cat("\n")

  new_fit(list(B = lapply(B_raw, symmetrize_min), B_raw = B_raw, sigma_jj = sigma_jj,
               Gamma = cbind(log(sigma_jj), matrix(0, p, q)), lambda = lambda, df = df),
          method = "Lasso")
}


#' Min-magnitude (AND) symmetrisation
#'
#' Keeps, for each pair (j, k), the entry of smaller magnitude of M_jk and M_kj
#' (Zhang & Li 2023, eq. 10), so an edge is kept only if selected from both ends.
#' @param M square matrix.
#' @return symmetric matrix with zero diagonal.
#' @export
symmetrize_min <- function(M) {
  Mt <- t(M)
  S <- ifelse(abs(M) <= abs(Mt), M, Mt)
  diag(S) <- 0
  S
}


#' Estimated neighbours of a node
#'
#' Nodes k with [B_h]_jk != 0 for some h and, for each neighbour, which terms
#' (h = 0 population, h >= 1 covariates) are nonzero.
#' @param fit a "dggm_fit".
#' @param j node.
#' @return named list (names = neighbours) of the nonzero h.
#' @export
neighbours <- function(fit, j) {
  q1 <- length(fit$B)
  nz <- vapply(fit$B, function(M) M[j, ] != 0, logical(nrow(fit$B[[1]])))   # p x (q+1)
  ks <- which(rowSums(nz) > 0)
  stats::setNames(lapply(ks, function(k) which(nz[k, ]) - 1L), ks)
}
