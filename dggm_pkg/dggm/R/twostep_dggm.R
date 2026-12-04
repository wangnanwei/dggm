## ---------------------------------------------------------------- Step 2 --------

## Penalised objective of eq. (7) (without the constant b_i term).
diag_objective <- function(gamma, Xf, a, c, lambda3) {
  eta <- pmin(pmax(drop(Xf %*% gamma), -30), 30)
  mean(0.5 * (a * exp(eta) + c * exp(-eta) - eta)) + lambda3 * sum(abs(gamma[-1]))
}

## Minimiser of the unpenalised intercept-only problem (closed form):
## mean(a) x^2 - x - mean(c) = 0 with x = exp(gamma_0).
diag_intercept_only <- function(a, c) {
  A <- mean(a); C <- mean(c)
  log((1 + sqrt(1 + 4 * A * C)) / (2 * A))
}

## Proximal Newton for Step 2 at a single lambda3 (intercept unpenalised).
## Newton step: with eta = X gamma,
##   g_i = 0.5 (a_i e^eta_i - c_i e^-eta_i - 1)     (derivative of the loss wrt eta_i)
##   w_i = 0.5 (a_i e^eta_i + c_i e^-eta_i)         (second derivative)
## the quadratic approximation is (1/2n) sum_i w_i (z_i - eta_i^new)^2 with
## working response z_i = eta_i - g_i / w_i, plus the L1 penalty. glmnet rescales the
## weights to sum to n, so it is called with lambda3 / mean(w).
fit_diag <- function(a, c, X, lambda3, gamma_init, max_iter = 50, tol = 1e-6) {
  Xf <- cbind(1, X)
  gamma <- gamma_init
  obj <- diag_objective(gamma, Xf, a, c, lambda3)
  for (it in seq_len(max_iter)) {
    eta <- pmin(pmax(drop(Xf %*% gamma), -30), 30)
    ea <- exp(eta); ec <- exp(-eta)
    g <- 0.5 * (a * ea - c * ec - 1)
    w <- pmax(0.5 * (a * ea + c * ec), 1e-10)
    zw <- eta - g / w
    nf <- glmnet::glmnet(X, zw, weights = w, family = "gaussian", alpha = 1,
                         lambda = lambda3 / mean(w), standardize = FALSE,
                         intercept = TRUE, thresh = 1e-10)
    target <- c(as.numeric(nf$a0), as.numeric(nf$beta))
    step <- 1
    repeat {                                   # step-halving: objective never increases
      cand <- gamma + step * (target - gamma)
      obj_c <- diag_objective(cand, Xf, a, c, lambda3)
      if (obj_c <= obj + 1e-12 || step < 1e-4) break
      step <- step / 2
    }
    done <- max(abs(cand - gamma)) < tol
    gamma <- cand; obj <- obj_c
    if (done) break
  }
  gamma
}

## Step 2 with lambda3 chosen by K-fold CV (held-out unpenalised loss).
## @return list(gamma, lambda3, cvm)
fit_diag_cv <- function(a, c, X, foldid, nlambda = 20, ratio = 0.01,
                        lambda_rule = "lambda.min") {
  q <- ncol(X); Xf <- cbind(1, X); n <- length(a)
  g0 <- diag_intercept_only(a, c)
  grad <- 0.5 * (a * exp(g0) - c * exp(-g0) - 1)
  lmax <- max(abs(crossprod(X, grad))) / n        # smallest lambda3 giving gamma_{-0} = 0
  lams <- lmax * exp(seq(0, log(ratio), length.out = nlambda))

  path <- function(idx) {                         # warm-started path on a subset
    G <- matrix(0, q + 1, nlambda)
    gm <- c(diag_intercept_only(a[idx], c[idx]), rep(0, q))
    for (l in seq_len(nlambda)) {
      gm <- fit_diag(a[idx], c[idx], X[idx, , drop = FALSE], lams[l], gm)
      G[, l] <- gm
    }
    G
  }
  K <- max(foldid)
  cvmat <- matrix(NA_real_, K, nlambda)
  for (k in seq_len(K)) {
    tr <- which(foldid != k); te <- which(foldid == k)
    G <- path(tr)
    cvmat[k, ] <- apply(G, 2, diag_objective, Xf = Xf[te, , drop = FALSE],
                        a = a[te], c = c[te], lambda3 = 0)
  }
  cvm <- colMeans(cvmat); cvse <- apply(cvmat, 2, stats::sd) / sqrt(K)
  l_min <- which.min(cvm)
  l_sel <- if (lambda_rule == "lambda.1se") min(which(cvm <= cvm[l_min] + cvse[l_min])) else l_min
  G <- path(seq_len(n))
  list(gamma = G[, l_sel], lambda3 = lams[l_sel], cvm = cvm)
}


## ---------------------------------------------------------------- Step 1 --------

## Fixed column scales of the design D_j (used instead of sparsegl's internal
## standardization, which would re-standardize W_j every time gamma_j changes and
## so change the penalty -- and the objective -- between iterations).
col_scale <- function(D) { sc <- sqrt(colMeans(D^2)); sc[sc == 0] <- 1; sc }

## z_j and the column-scaled W_j of eq. (4) for the current gamma_j.
make_zw <- function(D, yj, X, gamma, sc) {
  s <- exp(drop(cbind(1, X) %*% gamma) / 2)
  list(z = yj * s,                          # z_ij = Y_ij exp(t_ij / 2)
       W = sweep(D / s, 2, sc, "/"))        # W_ij = exp(-t_ij / 2) u_ih Y_ik / sc
}

## sparsegl call with the zero group weight on h = 0 (tiny weight as a fallback).
## eps: sparsegl's convergence tolerance. Its default (1e-8) makes fits with
## standardize = FALSE about 7x slower; 1e-5 is far below the outer tolerance.
sgl_call <- function(fun, W, z, groups, alpha, eps = 1e-5, ...) {
  pf <- c(0, rep(1, max(groups) - 1))           # no group penalty on h = 0
  run <- function(pf) fun(W, z, group = groups, family = "gaussian", asparse = alpha,
                          pf_group = pf, intercept = FALSE, standardize = FALSE,
                          eps = eps, ...)
  tryCatch(run(pf), error = function(e) { pf[1] <- 1e-3; run(pf) })
}

sgl_coef <- function(fit, s, ncolW) {
  b <- as.matrix(stats::coef(fit, s = s))
  if (nrow(b) == ncolW + 1) b <- b[-1, , drop = FALSE]    # drop the (zero) intercept
  b
}

## Step 1 with lambda chosen by K-fold CV. If `alpha` is a grid (e.g.
## c(0.25, 0.5, 0.75)), the model is cross-validated for each alpha with the same
## folds and the (alpha, lambda) pair with the smallest CV error is kept.
## @return list(beta, lambda, alpha, path, cv_alpha) -- path = the lambda sequence of
##   the selected alpha (kept for later iterations); cv_alpha = min CV error per alpha;
##   beta_jkh = -[B_h]_jk
fit_offdiag_cv <- function(D, yj, X, gamma, groups, alpha, foldid, lambda_rule, sc,
                           pop_match = FALSE, ...) {
  zw <- make_zw(D, yj, X, gamma, sc)
  b0 <- which(groups == 1)                     # population block h = 0
  fits <- lapply(alpha, function(a) {
    W <- zw$W
    if (pop_match) W[, b0] <- W[, b0] * a      # l1 penalty on block 0: a*lambda -> lambda
    sgl_call(sparsegl::cv.sparsegl, W, zw$z, groups, a, foldid = foldid, ...) })
  cv_alpha <- vapply(fits, function(f) min(f$cvm), numeric(1))
  k <- which.min(cv_alpha)
  cvfit <- fits[[k]]
  beta <- drop(sgl_coef(cvfit, lambda_rule, ncol(D)))
  if (pop_match) beta[b0] <- beta[b0] * alpha[k]
  list(beta = beta / sc,                                            # back to original scale
       lambda = cvfit[[lambda_rule]], alpha = alpha[k], path = cvfit$lambda,
       cv_alpha = stats::setNames(cv_alpha, alpha))
}

## Step 1 at a FIXED lambda. The model is fitted along `path` down to `lambda`
## (warm starts inside sparsegl), and the solution at `lambda` is returned.
fit_offdiag_fixed <- function(D, yj, X, gamma, groups, alpha, lambda, path, sc,
                              pop_match = FALSE, ...) {
  zw <- make_zw(D, yj, X, gamma, sc)
  b0 <- which(groups == 1)
  if (pop_match) zw$W[, b0] <- zw$W[, b0] * alpha
  above <- path[path > lambda]
  lam <- c(utils::tail(above, 5), lambda)   # short warm-start path just above lambda
  fit <- sgl_call(sparsegl::sparsegl, zw$W, zw$z, groups, alpha, lambda = lam, ...)
  beta <- drop(sgl_coef(fit, lambda, ncol(D)))
  if (pop_match) beta[b0] <- beta[b0] * alpha
  beta / sc
}


## ---------------------------------------------------------------- one node ------

## Smooth part of the node-j objective (negative log-likelihood / n, up to constants):
## (1/2n) sum_i [ e^{-t_i} (Y_ij e^{t_i} + f_i)^2 - t_i ].
node_loss <- function(D, yj, X, beta, gamma) {
  t <- drop(cbind(1, X) %*% gamma); f <- -drop(D %*% beta)
  mean(0.5 * (exp(-t) * (yj * exp(t) + f)^2 - t))
}

#' TwoStep-DGGM for one node
#'
#' Alternates Step 1 and Step 2 for node j until convergence (see \code{\link{twostep_dggm}}).
#' @details Iterations 1, ..., cv_iters choose lambda (and alpha, if \code{alpha} is a grid) in
#' Step 1 and lambda3 in Step 2 by CV;
#' later iterations keep them FIXED, so every step decreases the same penalised
#' objective. Stop when the largest parameter change is below \code{tol} or the relative
#' decrease of the loss is below \code{tol_obj}, or after \code{max_iter} iterations.
#' cv_all = TRUE: choose lambda (and alpha) and lambda3 by CV in EVERY iteration
#' (cv_iters is then ignored); the stopping rule is checked from iteration 2 on.
#' alpha_once = TRUE (with cv_all and an alpha grid): alpha is chosen by CV in the first
#' iteration only; lambda and lambda3 are still re-chosen by CV in every iteration.
#' pop_match = TRUE: the population block h = 0 (no group penalty) gets the l1 penalty
#' lambda instead of alpha * lambda (implemented by scaling its columns by alpha), so it
#' is not penalised more lightly than the covariate blocks.
#' @inheritParams twostep_dggm
#' @param j node.
#' @param foldid fold ids (length n), used in both steps.
#' @param nlambda_diag number of lambda3 values in the CV of Step 2.
#' @param cv_all,alpha_once,pop_match see Details.
#' @param ... passed to sparsegl.
#' @return list(beta, gamma, lambda, lambda3, alpha, path, n_iter, converged);
#'   beta_jkh = -[B_h]_jk.
#' @export
twostep_dggm_node <- function(y, X, j, alpha = 0.5, foldid, lambda_rule = "lambda.min",
                              cv_iters = 1, max_iter = 50, tol = 1e-3, tol_obj = 1e-4,
                              nlambda_diag = 20, cv_all = FALSE, alpha_once = FALSE,
                              pop_match = FALSE, ...) {
  p <- ncol(y); q <- ncol(X)
  D <- node_design(y, X, j)
  yj <- y[, j]
  groups <- rep(seq_len(q + 1), each = p - 1)
  sc <- col_scale(D)

  gamma <- c(-log(stats::var(yj)), rep(0, q))
  beta <- numeric(ncol(D))
  converged <- FALSE; loss_old <- Inf
  for (it in seq_len(max_iter)) {
    if (cv_all || it <= cv_iters) {              # tune by CV
      s1 <- fit_offdiag_cv(D, yj, X, gamma, groups, alpha, foldid, lambda_rule, sc,
                           pop_match = pop_match, ...)
      beta_new <- s1$beta; lambda <- s1$lambda; path <- s1$path
      alpha_sel <- s1$alpha                      # selected alpha (= alpha if scalar)
      if (alpha_once) alpha <- alpha_sel         # keep the alpha chosen in iteration 1
      f <- -drop(D %*% beta_new)                 # f_i = sum_{k,h} [B_h]_jk u_ih Y_ik
      s2 <- fit_diag_cv(a = yj^2, c = f^2, X = X, foldid = foldid,
                        nlambda = nlambda_diag, lambda_rule = lambda_rule)
      gamma_new <- s2$gamma; lambda3 <- s2$lambda3
    } else {                                     # tuning parameters fixed
      beta_new <- fit_offdiag_fixed(D, yj, X, gamma, groups, alpha_sel, lambda, path, sc,
                                    pop_match = pop_match, ...)
      f <- -drop(D %*% beta_new)
      gamma_new <- fit_diag(a = yj^2, c = f^2, X = X, lambda3 = lambda3,
                            gamma_init = gamma)
    }
    change <- max(max(abs(gamma_new - gamma)), max(abs(beta_new - beta)))
    beta <- beta_new; gamma <- gamma_new
    loss <- node_loss(D, yj, X, beta, gamma)
    rel_dec <- (loss_old - loss) / abs(loss)
    loss_old <- loss
    check <- if (cv_all) it > 1 else it > cv_iters
    if (check && (change < tol || abs(rel_dec) < tol_obj)) { converged <- TRUE; break }
  }
  list(beta = beta, gamma = gamma, lambda = lambda, lambda3 = lambda3, alpha = alpha_sel,
       path = path, n_iter = it, converged = converged)
}




## ---------------------------------------------------------------- all nodes -----

#' TwoStep-DGGM: covariate-dependent GGM with covariate-dependent diagonal
#'
#' The proposed two-step method (Li, Wang & Zhou, Section 3.2), tuned by
#' cross-validation.
#'
#' @details
#' Model for node j (u_0 = 1, t_ij = sum_h [B_h]_jj u_ih = gamma_j' (1, u_i)):
#'   K_jj(u) = exp(t_j),   K_jk(u) = sum_h [B_h]_jk u_h,
#'   z_ij := Y_ij exp(t_ij / 2) = sum_{k,h} beta_jkh W_ij,kh + e_ij,   e_ij ~ N(0, 1),
#'   W_ij,kh = exp(-t_ij / 2) u_ih Y_ik,   beta_jkh = -[B_h]_jk.
#'
#' For each node j, starting from gamma_j = (-log var(Y_j), 0, ..., 0), alternate
#'   Step 1 (off-diagonal, eq. 3-4): sparse group lasso of z_j on W_j given gamma_j,
#'           lambda (and alpha, if a grid is given) by K-fold CV (sparsegl);
#'           no group penalty on h = 0.
#'   Step 2 (diagonal, eq. 7): given B_j, minimise over gamma_j
#'           (1/2n) sum_i [ a_i e^{eta_i} + c_i e^{-eta_i} - eta_i ] + lambda3 sum_{h>=1} |gamma_jh|,
#'           a_i = Y_ij^2, c_i = (sum_{k,h} [B_h]_jk u_ih Y_ik)^2, eta_i = gamma_j'(1, u_i)
#'           (the b_i term of the paper does not depend on gamma_j and is dropped),
#'           by a proximal Newton method: each Newton step is the weighted lasso
#'           obtained from the second-order expansion (gradient / Hessian of Sec. 3.1),
#'           solved with glmnet, followed by step-halving on the penalised objective.
#'           lambda3 by K-fold CV on the held-out loss.
#' Iteration 1 chooses lambda and lambda3 by CV; later iterations keep them fixed,
#' until max|gamma_new - gamma_old| < tol and max|beta_new - beta_old| < tol
#' (or max_iter). Finally the off-diagonal estimates are symmetrized with the
#' min-magnitude rule (Zhang & Li 2023, eq. 10). The diagonal of node j comes from
#' node j's own fit.
#' The paper uses alpha = 0.25 and \code{cv_all = TRUE} (lambda and lambda3 re-tuned
#' by CV in every iteration).
#' @param y n x p responses.
#' @param X n x q covariates.
#' @param alpha lasso weight of the sparse group lasso in Step 1: a single value, or a
#'   grid such as c(0.25, 0.5, 0.75), in which case alpha is chosen per node by CV
#'   together with lambda (in the CV iterations) and then kept fixed.
#' @param nfolds CV folds, shared by all nodes and both steps.
#' @param lambda_rule "lambda.min" (CV minimum, default) or "lambda.1se".
#' @param foldid optional fold ids (length n); by default
#'   \code{sample(rep_len(seq_len(nfolds), n))}.
#' @param cv_iters number of initial iterations in which lambda and lambda3 are
#'   chosen by CV; afterwards they are kept fixed until convergence. Default 1.
#' @param max_iter,tol,tol_obj stop when the largest change in gamma_j and beta_j
#'   between two fixed-tuning iterations is below tol, or the relative decrease of the
#'   node's loss is below tol_obj, or after max_iter iterations.
#' @param n_cores number of cores (nodes are fitted in parallel on a PSOCK
#'   cluster when > 1; works on Windows).
#' @param verbose print progress messages.
#' @param ... passed to \code{\link{twostep_dggm_node}} (e.g. \code{cv_all = TRUE}: lambda (and alpha) and lambda3 chosen by CV in
#'   every iteration instead of only in the first \code{cv_iters}) and to sparsegl.
#' @return a "dggm_fit": list with B (symmetrised, q+1 matrices), B_raw,
#'   Gamma (p x (q+1)), lambda, lambda3, alpha (selected, per node), n_iter,
#'   converged (per node) and paths (lambda sequences).
#' @examples
#' \donttest{
#' set.seed(1)
#' g <- build_graph(p = 10, qe = 2)
#' pool <- sim_data(300, q = 5, pms = g$precisionmatrix, seed = 1, verbose = FALSE)
#' fit <- twostep_dggm(pool$y, pool$X, alpha = 0.25, cv_all = TRUE, verbose = FALSE)
#' fit
#' precision_matrix(fit, u = pool$X[1, ])
#' }
#' @export
twostep_dggm <- function(y, X, alpha = 0.5, nfolds = 5, lambda_rule = "lambda.min",
                         cv_iters = 1, max_iter = 50, tol = 1e-3, tol_obj = 1e-4,
                         n_cores = 1, foldid = NULL,
                         verbose = TRUE, ...) {
  if (!requireNamespace("sparsegl", quietly = TRUE))
    stop("Package 'sparsegl' is required: install.packages('sparsegl')")
  y <- as.matrix(y); X <- as.matrix(X)
  n <- nrow(y); p <- ncol(y); q <- ncol(X)
  if (is.null(foldid)) foldid <- sample(rep_len(seq_len(nfolds), n))

  one <- function(j, y, X, alpha, foldid, lambda_rule, cv_iters, max_iter, tol, tol_obj, ...)
    twostep_dggm_node(y, X, j, alpha = alpha, foldid = foldid, lambda_rule = lambda_rule,
                      cv_iters = cv_iters, max_iter = max_iter, tol = tol,
                      tol_obj = tol_obj, ...)
  if (verbose) message(sprintf("TwoStep-DGGM: %d nodes on %d core(s)...", p, n_cores))
  t0 <- proc.time()[3]
  if (n_cores <= 1) {                         # sequential: report progress per node
    res <- vector("list", p)
    for (j in seq_len(p)) {
      res[[j]] <- one(j, y = y, X = X, alpha = alpha, foldid = foldid,
                      lambda_rule = lambda_rule, cv_iters = cv_iters,
                      max_iter = max_iter, tol = tol, tol_obj = tol_obj, ...)
      if (verbose) {
        el <- proc.time()[3] - t0
        message(sprintf("  node %d/%d done (%d iterations) - %.0fs elapsed, ~%.0fs left",
                        j, p, res[[j]]$n_iter, el, el / j * (p - j)))
      }
    }
  } else {
    res <- node_apply(seq_len(p), one, n_cores = n_cores, y = y, X = X, alpha = alpha,
                      foldid = foldid, lambda_rule = lambda_rule, cv_iters = cv_iters,
                      max_iter = max_iter, tol = tol, tol_obj = tol_obj, ...)
  }

  B_raw <- replicate(q + 1, matrix(0, p, p), simplify = FALSE)
  Gamma <- matrix(0, p, q + 1)
  for (j in seq_len(p)) {
    for (h in seq_len(q + 1))
      B_raw[[h]][j, -j] <- -res[[j]]$beta[(h - 1) * (p - 1) + seq_len(p - 1)]
    Gamma[j, ] <- res[[j]]$gamma
  }
  get <- function(nm) vapply(res, function(r) as.numeric(r[[nm]]), numeric(1))
  out <- new_fit(list(B = lapply(B_raw, symmetrize_min), B_raw = B_raw, Gamma = Gamma,
                      lambda = get("lambda"), lambda3 = get("lambda3"), alpha = get("alpha"),
                      n_iter = get("n_iter"), converged = as.logical(get("converged")),
                      paths = lapply(res, `[[`, "path")), method = "TwoStep-DGGM")
  if (verbose) {
    message(sprintf("done in %.0fs: %d/%d nodes converged, iterations %d-%d",
                    proc.time()[3] - t0, sum(out$converged), p,
                    min(out$n_iter), max(out$n_iter)))
    if (length(alpha) > 1)
      message("selected alpha: ", paste(names(table(out$alpha)), "(", table(out$alpha), "nodes)",
                                        collapse = ", "))
  }
  out
}
