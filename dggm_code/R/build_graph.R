#' Simulate Gaussian Graphical Model Structures
#'
#' Generates random GGM structures (Power-Law and Erdos-Renyi) and corresponding precision matrices.
#'
#' @param p Positive integer. Dimension of the GGM (number of nodes). Default 50.
#' @param qe Positive integer. Number of distinct graphs/covariates to generate effects for. Default 6.
#' @return A list containing:
#' \item{graph}{A list of `igraph` objects.}
#' \item{precisionmatrix}{A list of precision matrices.}
#' @importFrom igraph sample_fitness_pl sample_gnp sample_gnm as_edgelist ecount
#' @importFrom stats runif
#' @examples
#' # Generate a structure for p=20 nodes and qe=3 graph effects
#' model_struct <- build_graph(p = 20, qe = 3)
#'
#' # Inspect the first precision matrix (population level)
#' model_struct$precisionmatrix[[1]][1:5, 1:5]
#' @export
build_graph <- function(p = 50, qe = 6) {
  # Input validation
  stopifnot(
    "p must be an integer >= 2" = is.numeric(p) && length(p) == 1 && p >= 2 && p == as.integer(p),
    "qe must be an integer >= 1" = is.numeric(qe) && length(qe) == 1 && qe >= 1 && qe == as.integer(qe)
  )
  p <- as.integer(p)
  qe <- as.integer(qe)

  g_list <- vector("list", qe)
  E_list <- vector("list", qe)

  # 1. First graph: Fitness Power-Law (Population level structure)
  g_list[[1]] <- igraph::sample_fitness_pl(p, 2*p , exponent.out = 2.5, exponent.in = -1)
  E_list[[1]] <- igraph::as_edgelist(g_list[[1]])

  # 2. Subsequent graphs: Erdos-Renyi (Covariate effects)
  for (i in seq_len(qe - 1) + 1L) {
    repeat {
      gtmp <- igraph::sample_gnp(p, 0.01)
      if (igraph::ecount(gtmp) > 0) break
    }
    g_list[[i]] <- gtmp
    E_list[[i]] <- igraph::as_edgelist(gtmp)
  }

  # 3. Build Precision Matrices (vectorized edge weight assignment)
  B_list <- vector("list", qe)
  for (j in seq_len(qe)) {
    Etmp <- E_list[[j]]
    Btmp <- matrix(0, nrow = p, ncol = p)
    ne <- nrow(Etmp)

    if (ne > 0) {
      signs <- sample(c(-1, 1), ne, replace = TRUE)
      weights <- stats::runif(ne, 0.5, 0.75)
      vals <- signs * weights

      # Assign both (i,j) and (j,i) at once for symmetry
      idx_upper <- cbind(Etmp[, 1], Etmp[, 2])
      idx_lower <- cbind(Etmp[, 2], Etmp[, 1])
      Btmp[idx_upper] <- vals
      Btmp[idx_lower] <- vals
    }
    B_list[[j]] <- Btmp
  }

  # 4. Row-sum normalization across all component matrices.
  # For each node j, we divide all entries in row j across all matrices by the
  # total absolute row sum, so that the combined off-diagonal magnitude stays
  # bounded. This is then symmetrized in step 5.
  for (j in seq_len(p)) {
    total_abs_row <- sum(vapply(B_list, function(B) sum(abs(B[j, ])), numeric(1)))
    if (total_abs_row > 0) {
      for (i in seq_len(qe)) {
        B_list[[i]][j, ] <- B_list[[i]][j, ] / total_abs_row
      }
    }
  }

  # 5. Symmetrize (normalization in step 4 operates on rows only)
  for (i in seq_len(qe)) {
    B_list[[i]] <- (B_list[[i]] + t(B_list[[i]])) / 2
  }

  structure(list(graph = g_list, precisionmatrix = B_list), class = "dggm_sim_struct")
}
