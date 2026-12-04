#' sim_data(): simulate data with covariate-dependent diagonal (heteroscedastic GGM)
#'
#' Simulates covariates u and Gaussian responses y | u ~ N(0, K(u)^{-1}), where
#'   off-diagonal:  K(u)_jk = [pms_1]_jk + sum_{h=1}^{qe-1} [pms_{h+1}]_jk u_h
#'   diagonal:      K(u)_jj = exp( nu[j, 1] + sum_{h=1}^{qe-1} nu[j, h+1] u_h )
#' so covariates 1, ..., qe-1 are the effective ones and qe - 1 < q.
#'
#' Covariate vectors are drawn in batches; an observation is kept only if K(u)
#' is positive definite (rejection sampling), until exactly `samplesize`
#' observations are kept. The covariate distribution is therefore the stated one
#' restricted to {u : K(u) positive definite}.
#'
#' Intended use: generate ONE large pool (e.g. samplesize = n_max * n_rep) and
#' save it; replicate r then uses a disjoint block of rows via get_replicate().
#' K(u_i) is not stored (it would take ~20 KB per row for p = 50); recompute it
#' with true_precision().
#'
#' @param samplesize Integer. Number of (accepted) observations to return.
#' @param q Integer. Total number of covariates (>= qe - 1). Default 100.
#' @param pms List of qe p x p matrices from build_graph()$precisionmatrix
#'   (population matrix first; diagonals are ignored).
#' @param nu Optional p x qe matrix of diagonal coefficients (intercept in column 1).
#'   If NULL it is generated with make_nu().
#' @param diag_type "exponential" (default) or "constant" (K_jj = diag_base).
#' @param diag_base Positive number, diagonal value when diag_type = "constant".
#' @param nu_intercept Intercept nu[j, 1] used by make_nu(). Default 0.2.
#' @param nu_range Length-2 vector, 0 < a <= b: covariate effects are +/- U(a, b),
#'   i.e. bounded away from zero. Default c(0.2, 0.5).
#' @param batch_size Number of covariate vectors drawn per batch. Default 5000.
#' @param seed Optional integer; if given, set.seed(seed) is called first and stored.
#' @param verbose Logical; show a progress bar. Default TRUE.
#' @param bin_idx Optional indices of the binary covariates (the rest are U(-1, 1)).
#'   Default NULL: a random half, drawn as in earlier versions (same random stream).
#' @param diag_idx Covariates that drive the diagonal, K_jj(u) = exp(nu[j,1] +
#'   sum_m nu[j, m+1] u_{diag_idx[m]}). Default NULL = 1, ..., qe - 1 (the edge covariates).
#' @return An object of class "dggm_data_hetero": a list with
#' \item{y}{samplesize x p response matrix.}
#' \item{X}{samplesize x q covariate matrix.}
#' \item{pms}{The input off-diagonal matrices (diagonals set to 0).}
#' \item{nu}{p x qe diagonal coefficients (column 1 = intercept).}
#' \item{bin_idx}{Indices of the binary covariates (the rest are U(-1, 1)).}
#' \item{accept_rate}{Proportion of drawn u with K(u) positive definite.}
#' \item{n_drawn}{Total number of covariate vectors drawn.}
#' \item{seed}{The seed used (or NULL).}
#' @importFrom stats rbinom runif rnorm
#' @examples
#' model <- build_graph(p = 20, qe = 3)
#' pool <- sim_data(samplesize = 2000, q = 50,
#'                                         pms = model$precisionmatrix, seed = 1)
#' dim(pool$y)                 # 2000 x 20 (always exactly samplesize rows)
#' d1 <- get_replicate(pool, n = 200, r = 1)   # rows 1-200
#' K1 <- true_precision(pool, rows = 1)[[1]]    # true K(u_1)
#' @export
sim_data <- function(samplesize, q = 100, pms, nu = NULL,
                                            diag_type = c("exponential", "constant"),
                                            diag_base = 1, nu_intercept = 0.2,
                                            nu_range = c(0.2, 0.5),
                                            batch_size = 5000, seed = NULL,
                                            verbose = TRUE, diag_idx = NULL,
                                            bin_idx = NULL) {
  diag_type <- match.arg(diag_type)
  qe <- length(pms)
  p <- nrow(pms[[1]])
  if (is.null(diag_idx)) diag_idx <- seq_len(qe - 1)   # covariates that drive the diagonal
  nd <- length(diag_idx)

  stopifnot(
    "samplesize must be a positive integer" =
      is.numeric(samplesize) && length(samplesize) == 1 && samplesize >= 1,
    "q must be >= qe - 1" = q >= (qe - 1),
    "pms must be a list of p x p matrices" =
      is.list(pms) && all(vapply(pms, function(m) is.matrix(m) && all(dim(m) == p), logical(1))),
    "diag_base must be positive" = is.numeric(diag_base) && diag_base > 0,
    "nu_intercept must be a number" = is.numeric(nu_intercept) && length(nu_intercept) == 1,
    "batch_size must be >= 1" = batch_size >= 1,
    "diag_idx must index covariates 1..q" = all(diag_idx >= 1 & diag_idx <= q)
  )
  if (!is.null(seed)) set.seed(seed)
  samplesize <- as.integer(samplesize)

  # 1. Diagonal coefficients
  if (is.null(nu)) {
    nu <- if (diag_type == "exponential") {
      make_nu(p, nd + 1, nu_intercept = nu_intercept, nu_range = nu_range)
    } else {
      cbind(rep(log(diag_base), p), matrix(0, p, nd))   # exp(log(diag_base)) = diag_base
    }
  }
  stopifnot("nu must be a p x (length(diag_idx)+1) matrix" =
              is.matrix(nu) && nrow(nu) == p && ncol(nu) == nd + 1)

  # 2. Covariate types (fixed for the whole pool): half Bernoulli(0.5), half U(-1, 1)
  #    (bin_idx = NULL: random half, as before; otherwise the given covariates are binary)
  bin_idx <- if (is.null(bin_idx)) sort(sample.int(q, round(q / 2))) else sort(as.integer(bin_idx))
  cont_idx <- setdiff(seq_len(q), bin_idx)

  # 3. Off-diagonal matrices stacked as p^2 x qe (diagonals zeroed)
  pms <- lapply(pms, function(M) { diag(M) <- 0; M })
  Bmat <- vapply(pms, as.vector, numeric(p * p))

  # 4. Rejection sampling in batches
  y <- matrix(NA_real_, samplesize, p)
  X <- matrix(NA_real_, samplesize, q)
  n_ok <- 0L; n_drawn <- 0L
  if (verbose) pb <- utils::txtProgressBar(min = 0, max = samplesize, style = 3)

  while (n_ok < samplesize) {
    nb <- batch_size
    U <- matrix(0, nb, q)
    U[, bin_idx]  <- stats::rbinom(nb * length(bin_idx), 1, 0.5)
    U[, cont_idx] <- stats::runif(nb * length(cont_idx), -1, 1)

    Xe <- cbind(1, U[, seq_len(qe - 1), drop = FALSE])   # (1, u_1, ..., u_{qe-1})
    Koff <- Xe %*% t(Bmat)                                 # nb x p^2, all K's at once
    Xd <- cbind(1, U[, diag_idx, drop = FALSE])            # (1, u_h : h in diag_idx)
    Dg <- exp(Xd %*% t(nu))                                # nb x p diagonals

    for (b in seq_len(nb)) {
      n_drawn <- n_drawn + 1L
      K <- matrix(Koff[b, ], p, p)
      diag(K) <- Dg[b, ]
      R <- tryCatch(chol(K), error = function(e) NULL)   # K = R'R
      if (is.null(R)) next                                # not positive definite: reject
      n_ok <- n_ok + 1L
      y[n_ok, ] <- backsolve(R, stats::rnorm(p))          # cov = (R'R)^{-1} = K^{-1}
      X[n_ok, ] <- U[b, ]
      if (n_ok == samplesize) break
    }
    if (verbose) utils::setTxtProgressBar(pb, n_ok)
  }
  if (verbose) {
    close(pb)
    message(sprintf("Kept %d of %d draws (acceptance rate %.3f).",
                    n_ok, n_drawn, n_ok / n_drawn))
  }

  structure(
    list(y = y, X = X, pms = pms, nu = nu, diag_idx = diag_idx, bin_idx = bin_idx,
         accept_rate = n_ok / n_drawn, n_drawn = n_drawn, seed = seed),
    class = "dggm_data_hetero"
  )
}


#' Diagonal coefficient matrix nu (p x qe; intercept in column 1)
#'
#' All qe - 1 effects are nonzero and bounded away from zero:
#' nu[j, h+1] = s * U(nu_range[1], nu_range[2]) with a random sign s.
#' @export
make_nu <- function(p, qe, nu_intercept = 0.2, nu_range = c(0.2, 0.5)) {
  stopifnot(length(nu_range) == 2, 0 < nu_range[1], nu_range[1] <= nu_range[2])
  m <- p * (qe - 1)
  eff <- sample(c(-1, 1), m, replace = TRUE) * stats::runif(m, nu_range[1], nu_range[2])
  cbind(rep(nu_intercept, p), matrix(eff, p, qe - 1))
}


#' Data for replicate r of size n: the disjoint block of rows (r-1)*n + 1, ..., r*n
#' @export
get_replicate <- function(pool, n, r) {
  rows <- (r - 1) * n + seq_len(n)
  if (max(rows) > nrow(pool$y))
    stop(sprintf("Pool has %d rows; replicate %d of size %d needs %d.",
                 nrow(pool$y), r, n, max(rows)))
  list(y = pool$y[rows, , drop = FALSE], X = pool$X[rows, , drop = FALSE], rows = rows)
}


#' True precision matrices K(u_i) for the given rows of the pool (list of p x p)
#' @export
true_precision <- function(pool, rows) {
  qe <- length(pool$pms); p <- nrow(pool$nu)
  Bmat <- vapply(pool$pms, as.vector, numeric(p * p))
  Xe <- cbind(1, pool$X[rows, seq_len(qe - 1), drop = FALSE])
  di <- if (is.null(pool$diag_idx)) seq_len(qe - 1) else pool$diag_idx
  Koff <- Xe %*% t(Bmat); Dg <- exp(cbind(1, pool$X[rows, di, drop = FALSE]) %*% t(pool$nu))
  lapply(seq_along(rows), function(i) {
    K <- matrix(Koff[i, ], p, p); diag(K) <- Dg[i, ]; K
  })
}
