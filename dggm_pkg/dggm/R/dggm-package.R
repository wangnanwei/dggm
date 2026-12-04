#' dggm: covariate-dependent Gaussian graphical models
#'
#' Model: for covariates u = (u_1, ..., u_q) and u_0 = 1, the response
#' Y | u ~ N(0, K(u)^{-1}) with
#' \deqn{K_{jk}(u) = \sum_{h=0}^q [B_h]_{jk} u_h \ (j \ne k), \qquad
#'       K_{jj}(u) = \exp(\gamma_j^\top (1, u)).}
#'
#' Estimation (all node-wise, combined with the min-magnitude AND rule):
#' * \code{\link{twostep_dggm}}: the proposed TwoStep-DGGM (covariate-dependent diagonal);
#' * \code{\link{reggmm}}: RegGMM of Zhang & Li (2023), sparse group lasso, constant diagonal;
#' * \code{\link{lasso_nodewise}}: node-wise lasso, constant diagonal.
#'
#' Every fit is an object of class \code{"dggm_fit"}: a list with \code{B} (q+1 symmetric
#' p x p matrices, estimates of B_0, ..., B_q) and \code{Gamma} (p x (q+1) diagonal
#' coefficients). Use \code{\link{precision_matrix}} for K(u), \code{\link{edges}} for the selected
#' edges and \code{\link{evaluate_fit}} against a known truth.
#'
#' Simulation: \code{\link{build_graph}}, \code{\link{sim_data}}, \code{\link{get_replicate}},
#' \code{\link{paper_design}} and \code{\link{paper_pool}} (the designs of simulation studies 12 and 14).
#'
#' @references Zhang, J. and Li, Y. (2023). High-dimensional Gaussian graphical
#'   regression models with covariates. JASA 118, 2088-2100.
#' @keywords internal
"_PACKAGE"
