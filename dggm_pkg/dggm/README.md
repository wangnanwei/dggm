# dggm

R package for the paper *High-Dimensional Covariate-Dependent Graphical Models for Evaluating Brain Connectivity Networks* (Qiong Li, Nanwei Wang, Le Zhou).

## Model

The response is Y | u ~ N(0, K(u)⁻¹) with

- K_jk(u) = Σ_h [B_h]_jk u_h for j ≠ k, where u_0 = 1;
- K_jj(u) = exp(γ_j'(1, u)), a diagonal that depends on the covariates.

## Install

Install the dependencies once:

```r
install.packages(c("glmnet", "sparsegl", "igraph"))
```

Then install the package from the source file. It is pure R, so Rtools is not needed:

```r
install.packages("dggm_0.1.0.tar.gz", repos = NULL, type = "source")
```

## Functions

| Purpose | Functions |
|---|---|
| Estimation | `twostep_dggm()` (proposed method), `reggmm()` (Zhang & Li 2023), `lasso_nodewise()` |
| One node | `twostep_dggm_node()`, `reggmm_node()`, `lasso_node()`, `node_design()` |
| Using a fit | `print()`, `precision_matrix(fit, u)`, `edges(fit)`, `neighbours(fit, j)` |
| Simulation | `build_graph()`, `sim_data()`, `get_replicate()`, `true_precision()`, `make_nu()` |
| Paper designs | `paper_design(12 / 14)`, `paper_pool()`, `paper_foldid()`, `paper_fit()` |
| Evaluation | `evaluate_fit()`, `truth_from_pool()`, `roc_all()`, `plot_roc()` |

Each fit is a `"dggm_fit"`: a list with `B`, the estimates of B_0, …, B_q (min-magnitude AND symmetrisation), and `Gamma`, the p × (q+1) matrix of diagonal coefficients.

## Example

```r
library(dggm)
pool <- paper_pool(12)                        # study 12: true model + data (seed 2031)
out  <- paper_fit(pool, n = 500, r = 1, n_cores = 8)
out$results                                   # TPR, FPR, errors, time for the 3 methods

## your own data (y: n x p, X: n x q)
fit <- twostep_dggm(y, X, alpha = 0.25, cv_all = TRUE, n_cores = 8)
edges(fit); precision_matrix(fit, X[1, ])
```

The paper settings are:

- alpha = 0.25;
- 5-fold CV with lambda at the CV minimum;
- for TwoStep-DGGM, `cv_all = TRUE` (re-tuning in every iteration).

The paper studies are simulation studies 12 and 14 (100 replicates each, n = 500, 1000, 2000, 3000). `paper_pool()` and `paper_fit()` give the same data and fits as those simulation runs for the same n and r.

A complete example is in `system.file("scripts", "paper_example.R", package = "dggm")`.
