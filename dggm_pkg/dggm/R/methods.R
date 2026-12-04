## constructor: adds the class and the method name
new_fit <- function(x, method) {
  x$method <- method
  structure(x, class = c("dggm_fit", "list"))
}

#' Print a dggm fit
#'
#' @param x a "dggm_fit".
#' @param ... ignored.
#' @return \code{x}, invisibly.
#' @export
print.dggm_fit <- function(x, ...) {
  p <- nrow(x$Gamma); q <- length(x$B) - 1
  up <- upper.tri(diag(p))
  nz <- vapply(x$B, function(M) sum(M[up] != 0), numeric(1))
  cat(sprintf("%s fit: p = %d nodes, q = %d covariates\n", x$method, p, q))
  cat(sprintf("  population edges (B_0): %d\n", nz[1]))
  cat(sprintf("  covariate edge terms (B_1..B_q): %d, on %d covariates\n",
              sum(nz[-1]), sum(nz[-1] > 0)))
  gd <- x$Gamma[, -1, drop = FALSE] != 0
  cat(sprintf("  diagonal covariate effects: %d, on %d covariates\n",
              sum(gd), sum(colSums(gd) > 0)))
  if (!is.null(x$converged))
    cat(sprintf("  converged nodes: %d/%d\n", sum(x$converged), p))
  invisible(x)
}

#' Estimated precision matrix at a covariate value
#'
#' K(u) with K_jk(u) = sum_h [B_h]_jk u_h (j != k) and
#' K_jj(u) = exp(Gamma[j, ] (1, u)).
#' @param fit a "dggm_fit".
#' @param u covariate vector of length q (without the leading 1), or an
#'   m x q matrix (one row per covariate value).
#' @return p x p matrix (vector \code{u}) or a list of p x p matrices (matrix \code{u}).
#' Note: K(u) is not guaranteed to be positive definite.
#' @export
precision_matrix <- function(fit, u) {
  single <- is.null(dim(u))
  U <- if (single) matrix(u, nrow = 1) else as.matrix(u)
  p <- nrow(fit$Gamma)
  stopifnot("u must have q = length(fit$B) - 1 entries" = ncol(U) == length(fit$B) - 1)
  K <- precision_at(fit$B, fit$Gamma, U)
  out <- lapply(seq_len(nrow(U)), function(i) {
    M <- matrix(K$off[i, ], p, p); diag(M) <- K$diag[i, ]; M })
  if (single) out[[1]] else out
}

#' Selected edge terms of a fit
#'
#' @param fit a "dggm_fit".
#' @param terms which terms to list: h = 0 is the population network B_0,
#'   h >= 1 the effect of covariate h. Default all.
#' @return data.frame(j, k, h, value) with one row per nonzero [B_h]_jk, j < k.
#' @export
edges <- function(fit, terms = seq_along(fit$B) - 1) {
  p <- nrow(fit$Gamma)
  up <- which(upper.tri(diag(p)), arr.ind = TRUE)
  out <- do.call(rbind, lapply(terms, function(h) {
    v <- fit$B[[h + 1]][up]; nz <- v != 0
    if (!any(nz)) return(NULL)
    data.frame(j = up[nz, 1], k = up[nz, 2], h = h, value = v[nz])
  }))
  if (is.null(out)) out <- data.frame(j = integer(), k = integer(), h = integer(), value = numeric())
  out[order(out$h, out$j, out$k), , drop = FALSE]
}
