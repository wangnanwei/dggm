## pad a p x L' path matrix to L columns by repeating the last column
pad_path <- function(M, L) {
  M <- as.matrix(M)
  if (ncol(M) < L) M <- cbind(M, M[, rep(ncol(M), L - ncol(M)), drop = FALSE])
  M[, seq_len(L), drop = FALSE]
}

## ---- node-wise supports along the grid: (p-1)(q+1) x L logical matrices ----

roc_node_lasso <- function(j, y, X, L) {
  D <- node_design(y, X, j)
  fit <- glmnet::glmnet(D, y[, j], alpha = 1, intercept = FALSE,
                        nlambda = L, lambda.min.ratio = 0.01)
  pad_path(fit$beta, L) != 0
}

roc_node_reggmm <- function(j, y, X, L, alpha) {
  D <- node_design(y, X, j)
  groups <- rep(seq_len(ncol(X) + 1), each = ncol(y) - 1)
  sc <- col_scale(D)
  fit <- sgl_call(sparsegl::sparsegl, sweep(D, 2, sc, "/"), y[, j], groups, alpha,
                  nlambda = L, lambda.factor = 0.01)
  pad_path(fit$beta, L) != 0
}

roc_node_twostep <- function(j, y, X, L, alpha, gamma_init, lambda3,
                             max_iter = 50, tol = 1e-3, tol_obj = 1e-4) {
  D <- node_design(y, X, j)
  yj <- y[, j]
  groups <- rep(seq_len(ncol(X) + 1), each = ncol(y) - 1)
  sc <- col_scale(D)
  zw <- make_zw(D, yj, X, gamma_init, sc)              # grid from the fitted diagonal
  grid <- sgl_call(sparsegl::sparsegl, zw$W, zw$z, groups, alpha,
                   nlambda = L, lambda.factor = 0.01)$lambda
  grid <- c(grid, rep(grid[length(grid)], L - length(grid)))
  S <- matrix(FALSE, ncol(D), L)
  gamma <- gamma_init; beta <- numeric(ncol(D))
  for (l in seq_len(L)) {
    loss_old <- Inf
    for (it in seq_len(max_iter)) {
      beta_new <- fit_offdiag_fixed(D, yj, X, gamma, groups, alpha, grid[l], grid, sc)
      f <- -drop(D %*% beta_new)
      gamma_new <- fit_diag(yj^2, f^2, X, lambda3, gamma)
      change <- max(max(abs(gamma_new - gamma)), max(abs(beta_new - beta)))
      beta <- beta_new; gamma <- gamma_new
      loss <- node_loss(D, yj, X, beta, gamma)
      rel_dec <- (loss_old - loss) / abs(loss); loss_old <- loss
      if (change < tol || abs(rel_dec) < tol_obj) break
    }
    S[, l] <- beta != 0
  }
  S
}

## ---- combine node-wise supports into TPR / FPR along the grid ----

## supp: list over nodes of (p-1)(q+1) x L logical matrices
## B_true: list of q+1 true matrices (truth_from_pool(pool)$B)
roc_rates <- function(supp, B_true) {
  p <- nrow(B_true[[1]]); q1 <- length(B_true); L <- ncol(supp[[1]])
  up <- upper.tri(diag(p))
  T <- vapply(B_true, function(M) M[up] != 0, logical(sum(up)))   # pairs x (q+1)
  Xact <- colSums(T[, -1, drop = FALSE]) > 0                       # truly active covariates
  out <- matrix(NA_real_, L, 4, dimnames = list(NULL, c("TPR", "FPR", "TPR_X", "FPR_X")))
  for (l in seq_len(L)) {
    E <- vapply(seq_len(q1), function(h) {
      S <- matrix(FALSE, p, p)
      for (j in seq_len(p)) S[j, -j] <- supp[[j]][(h - 1) * (p - 1) + seq_len(p - 1), l]
      (S & t(S))[up]                                               # AND rule
    }, logical(sum(up)))
    Xsel <- colSums(E[, -1, drop = FALSE]) > 0                      # covariate h selected
    out[l, ] <- c(mean(E[T]), mean(E[!T]), mean(Xsel[Xact]), mean(Xsel[!Xact]))
  }
  data.frame(l = seq_len(L), out)
}

#' ROC curves of the three methods on one dataset
#'
#' For each method and node j, the node-wise model is fitted over a grid of L
#' penalty values lambda_j,1 > ... > lambda_j,L (from lambda_max_j down to
#' 0.01 * lambda_max_j). For grid point l, the p node-wise supports are combined
#' with the AND rule (an edge term [B_h]_jk is selected only if it is selected in
#' both node j's and node k's regression -- the support of the min-magnitude
#' symmetrization, eq. 10), and TPR / FPR are computed over the pairs j < k.
#'
#'   Lasso        : glmnet lasso path (constant diagonal)
#'   RegGMM       : sparsegl path, alpha fixed (constant diagonal)
#'   TwoStep-DGGM : for each lambda on the grid, Step 1 and Step 2 are alternated
#'                  to convergence (lambda3 fixed at the CV value of the main fit,
#'                  warm start from the previous grid point)
#' @param y,X data (n x p responses, n x q covariates).
#' @param pool the pool from \code{\link{sim_data}} (supplies the truth).
#' @param alpha sparse group lasso alpha (one value).
#' @param L number of grid points.
#' @param n_cores number of cores.
#' @param fit_twostep the twostep_dggm() fit on the same data (supplies the
#'   fitted diagonal as starting value and lambda3).
#' @return data.frame(method, l, TPR, FPR, TPR_X, FPR_X): TPR/FPR of all edge terms B,
#'   and of covariate selection (covariate h selected if any [B_h]_jk != 0), as in evaluate_fit()
#' @export
roc_all <- function(y, X, pool, fit_twostep, alpha = 0.5, L = 20, n_cores = 1) {
  if (length(alpha) != 1) stop("ROC curves are drawn for one alpha at a time")
  B_true <- truth_from_pool(pool)$B
  p <- ncol(y)
  message("ROC: Lasso ..."); s1 <- node_apply(seq_len(p), roc_node_lasso, n_cores, y = y, X = X, L = L)
  message("ROC: RegGMM ..."); s2 <- node_apply(seq_len(p), roc_node_reggmm, n_cores,
                                                y = y, X = X, L = L, alpha = alpha)
  message("ROC: TwoStep-DGGM ...")
  one <- function(j, y, X, L, alpha, G, lam3)
    roc_node_twostep(j, y, X, L, alpha, gamma_init = G[j, ], lambda3 = lam3[j])
  s3 <- node_apply(seq_len(p), one, n_cores, y = y, X = X, L = L, alpha = alpha,
                   G = fit_twostep$Gamma, lam3 = fit_twostep$lambda3)
  rbind(data.frame(method = "Lasso", roc_rates(s1, B_true)),
        data.frame(method = "RegGMM", roc_rates(s2, B_true)),
        data.frame(method = "TwoStep-DGGM", roc_rates(s3, B_true)))
}

#' Plot ROC curves
#'
#' Two panels (all edge terms B, and covariate selection X), with the CV-selected
#' points of each method marked.
#' @param roc output of \code{\link{roc_all}}.
#' @param cv_points optional matrix with rows TPR_B, FPR_B, TPR_X, FPR_X and one
#'   column per method (e.g. \code{sapply(fits, evaluate_fit, pool = pool, X = X)}).
#' @param file optional png file name; default draws on the current device.
#' @return invisible NULL.
#' @export
plot_roc <- function(roc, cv_points = NULL, file = NULL) {
  if (!is.null(file)) { grDevices::png(file, width = 1800, height = 850, res = 150)
                        on.exit(grDevices::dev.off()) }
  meths <- unique(roc$method)
  cols <- c("Lasso" = "#1b9e77", "RegGMM" = "#d95f02", "TwoStep-DGGM" = "#7570b3")[meths]
  op <- graphics::par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1)); on.exit(graphics::par(op), add = TRUE)
  panels <- list(c("FPR", "TPR", "TPR_B", "FPR_B", "All edge terms (h = 0, ..., q)"),
                 c("FPR_X", "TPR_X", "TPR_X", "FPR_X", "Covariate selection (X)"))
  for (pn in panels) {
    graphics::plot(NA, xlim = c(0, max(roc[[pn[1]]], na.rm = TRUE)), ylim = c(0, 1),
                   xlab = "False positive rate", ylab = "True positive rate", main = pn[5])
    for (m in meths) {
      r <- roc[roc$method == m, ]
      graphics::lines(r[[pn[1]]], r[[pn[2]]], col = cols[m], lwd = 2)
      if (!is.null(cv_points))
        graphics::points(cv_points[pn[4], m], cv_points[pn[3], m], col = cols[m], pch = 19, cex = 1.4)
    }
    graphics::legend("bottomright", legend = c(meths, "CV-selected"), col = c(cols, "black"),
                     lwd = c(rep(2, length(meths)), NA), pch = c(rep(NA, length(meths)), 19), bty = "n")
  }
  invisible(NULL)
}
