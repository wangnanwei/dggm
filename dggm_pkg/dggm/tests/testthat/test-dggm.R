small_pool <- function() {
  set.seed(1)
  g <- build_graph(p = 8, qe = 2)
  sim_data(400, q = 4, pms = g$precisionmatrix, seed = 1, verbose = FALSE)
}
has_sparsegl <- function()
  requireNamespace("sparsegl", quietly = TRUE) && utils::packageVersion("sparsegl") >= "1.0.0"

test_that("simulation returns the requested sizes", {
  pool <- small_pool()
  expect_equal(dim(pool$y), c(400, 8))
  expect_equal(dim(pool$X), c(400, 4))
  ds <- get_replicate(pool, n = 100, r = 2)
  expect_equal(ds$rows, 101:200)
  K <- true_precision(pool, rows = 1)[[1]]
  expect_true(all(eigen(K, only.values = TRUE)$values > 0))
  expect_error(get_replicate(pool, n = 300, r = 2))
})

test_that("pools are sequential: row k does not depend on the pool size", {
  set.seed(1); g <- build_graph(p = 8, qe = 2)
  a <- sim_data(200, q = 4, pms = g$precisionmatrix, seed = 3, verbose = FALSE, batch_size = 50)
  b <- sim_data(100, q = 4, pms = g$precisionmatrix, seed = 3, verbose = FALSE, batch_size = 50)
  expect_equal(a$y[1:100, ], b$y)
})

test_that("node-wise lasso gives a symmetric dggm_fit", {
  pool <- small_pool()
  fit <- lasso_nodewise(pool$y, pool$X, verbose = FALSE)
  expect_s3_class(fit, "dggm_fit")
  expect_length(fit$B, 5)
  expect_equal(fit$B[[1]], t(fit$B[[1]]))
  ev <- evaluate_fit(fit, pool, pool$X)
  expect_true(all(c("TPR_B", "FPR_B", "err_K") %in% names(ev)))
  K <- precision_matrix(fit, pool$X[1, ])
  expect_equal(dim(K), c(8, 8))
  expect_s3_class(edges(fit), "data.frame")
  expect_output(print(fit), "Lasso fit")
})

test_that("a given foldid makes the fit reproducible", {
  pool <- small_pool()
  f <- paper_foldid(400, 1)
  a <- lasso_nodewise(pool$y, pool$X, foldid = f, verbose = FALSE)
  set.seed(99)
  b <- lasso_nodewise(pool$y, pool$X, foldid = f, verbose = FALSE)
  expect_equal(a$B, b$B)
})

test_that("RegGMM and TwoStep-DGGM run", {
  skip_if_not(has_sparsegl())
  pool <- small_pool()
  r <- reggmm(pool$y, pool$X, alpha = 0.25, verbose = FALSE)
  t <- twostep_dggm(pool$y, pool$X, alpha = 0.25, cv_all = TRUE, verbose = FALSE)
  expect_s3_class(r, "dggm_fit"); expect_s3_class(t, "dggm_fit")
  expect_equal(dim(t$Gamma), c(8, 5))
})

test_that("paper designs are defined", {
  expect_equal(paper_design(12)$diag_idx, 6:10)
  expect_equal(paper_design(14)$qe, 11)
  expect_error(paper_design(13))
  expect_error(paper_design(15))
})
