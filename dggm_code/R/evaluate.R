#' Evaluation of an estimated covariate-dependent GGM against the truth in the pool.
#'
#' Notation: K(u) is the precision matrix at covariate u (u_0 = 1),
#'   K_jk(u) = sum_h [B_h]_jk u_h  (j != k),   K_jj(u) = exp( sum_h Gamma[j, h+1] u_h ).
#' A fitted model is a list with
#'   B     : list of q+1 p x p matrices (estimates of B_0, ..., B_q; diagonals ignored)
#'   Gamma : p x (q+1) matrix (estimates of the diagonal coefficients)
#' e.g. the output of lasso_nodewise(), whose Gamma = (log sigma_jj, 0, ..., 0).
#'
#' Requires sim_data.R (for true_precision-style reconstruction of K from the pool).


#' Truth in the same layout as a fit: B (q+1 matrices, zero for covariates with
#' no effect) and Gamma (p x (q+1)).
truth_from_pool <- function(pool) {
  p <- nrow(pool$nu); q <- ncol(pool$X); qe <- length(pool$pms)
  B <- replicate(q + 1, matrix(0, p, p), simplify = FALSE)
  for (k in seq_len(qe)) { B[[k]] <- pool$pms[[k]]; diag(B[[k]]) <- 0 }
  Gamma <- matrix(0, p, q + 1)
  di <- if (is.null(pool$diag_idx)) seq_len(qe - 1) else pool$diag_idx
  Gamma[, c(1, di + 1)] <- pool$nu
  list(B = B, Gamma = Gamma)
}


#' K(u_i) for all rows of X (u without the leading 1), for a model (B, Gamma).
#' Returns list(off = n x p^2 off-diagonal parts, diag = n x p diagonals).
precision_at <- function(B, Gamma, X) {
  p <- nrow(Gamma); Xf <- cbind(1, X)
  nz <- which(vapply(B, function(M) any(M[row(M) != col(M)] != 0), logical(1)))
  off <- if (length(nz)) {
    Bmat <- vapply(B[nz], function(M) { diag(M) <- 0; as.vector(M) }, numeric(p * p))
    Xf[, nz, drop = FALSE] %*% t(Bmat)
  } else matrix(0, nrow(Xf), p * p)
  list(off = off, diag = exp(Xf %*% t(Gamma)))
}


#' All evaluation criteria for one fit.
#' @param fit   list(B, Gamma) as above.
#' @param pool  the pool from sim_data() (supplies the truth).
#' @param X     covariates at which K is compared (e.g. ds$X of the replicate).
#' @return named vector:
#'  Selection of off-diagonal terms [B_h]_jk (each pair j < k counted once, all h):
#'   TPR_B, FPR_B        all terms, h = 0, ..., q
#'  Covariate (group) selection: covariate h >= 1 counts as selected when at least one
#'  of its off-diagonal effects [B_h]_jk (j < k) is nonzero, i.e. u_h modifies the network;
#'  it is truly active when [B_h] has a nonzero off-diagonal entry in the truth:
#'   TPR_X, FPR_X        over the q covariates
#'  Estimation (as in Zhang & Li 2023, Table 1):
#'   err_B      = sum_j || Bhat_{j,-j,.} - B_{j,-j,.} ||_2   (l2 norm over k != j and all h)
#'   err_K_off  = (1/n) sum_i || Khat(u_i) - K(u_i) ||_{F,off}^2
#'  Diagonal:
#'   err_K_diag = (1/n) sum_i sum_j ( Khat_jj(u_i) - K_jj(u_i) )^2
#'   err_Gamma  = sum_j || gammahat_j - gamma_j ||_2
#'   TPR_G, FPR_G  selection of diagonal covariate effects Gamma[j, h+1], h >= 1
#'  Overall:
#'   err_K      = err_K_off + err_K_diag = (1/n) sum_i ||Khat(u_i) - K(u_i)||_F^2
#'   rel_err_K  = (1/n) sum_i ||Khat(u_i) - K(u_i)||_F / ||K(u_i)||_F
evaluate_fit <- function(fit, pool, X) {
  tru <- truth_from_pool(pool)
  p <- nrow(tru$Gamma); q1 <- length(tru$B)
  stopifnot(length(fit$B) == q1, all(dim(fit$Gamma) == dim(tru$Gamma)))

  rate <- function(sel, act) if (any(act)) mean(sel[act]) else NA_real_

  ## selection of off-diagonal terms: upper triangle, h = 0..q
  up <- upper.tri(diag(p))
  E <- vapply(fit$B, function(M) M[up] != 0, logical(sum(up)))   # pairs x (q+1)
  T <- vapply(tru$B, function(M) M[up] != 0, logical(sum(up)))
  Xsel <- colSums(E[, -1, drop = FALSE]) > 0                     # covariate h selected
  Xact <- colSums(T[, -1, drop = FALSE]) > 0                     # covariate h active
  sel <- c(
    TPR_B = rate(E, T),        FPR_B = rate(E, !T),
    TPR_X = rate(Xsel, Xact),  FPR_X = rate(Xsel, !Xact))

  ## estimation error of B (node-wise l2 norms, summed over nodes)
  dB <- vapply(seq_len(q1), function(h) {
    D <- fit$B[[h]] - tru$B[[h]]; diag(D) <- 0; rowSums(D^2) }, numeric(p))
  err_B <- sum(sqrt(rowSums(dB)))

  ## diagonal coefficients
  err_Gamma <- sum(sqrt(rowSums((fit$Gamma - tru$Gamma)^2)))
  Gsel <- fit$Gamma[, -1] != 0; Gact <- tru$Gamma[, -1] != 0

  ## precision matrices at the observed covariates
  Kt <- precision_at(tru$B, tru$Gamma, X)
  Ke <- precision_at(fit$B, fit$Gamma, X)
  d_off <- rowSums((Ke$off - Kt$off)^2)
  d_dg  <- rowSums((Ke$diag - Kt$diag)^2)
  normK <- sqrt(rowSums(Kt$off^2) + rowSums(Kt$diag^2))

  c(sel, err_B = err_B,
    err_K_off = mean(d_off), err_K_diag = mean(d_dg),
    err_Gamma = err_Gamma, TPR_G = rate(Gsel, Gact), FPR_G = rate(Gsel, !Gact),
    err_K = mean(d_off + d_dg), rel_err_K = mean(sqrt(d_off + d_dg) / normK))
}
