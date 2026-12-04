# dggm_code — code for the simulations of the DGGM paper

Code for the paper *High-Dimensional Covariate-Dependent Graphical Models for Evaluating Brain Connectivity Networks* (Li, Wang, Zhou). The paper compares three methods:

- **Lasso**: node-wise lasso with a constant diagonal.
- **RegGMM**: Zhang & Li (2023); a node-wise sparse group lasso with a constant diagonal.
- **TwoStep-DGGM**: the proposed method, with a covariate-dependent diagonal K_jj(u) = exp(γ_j'(1,u)).

This folder is a clean copy of the code. 

## Layout

```
dggm_code/
  R/              core functions (source these)
  data/           data pools (true model + simulated rows, seed 2031)
  studies/        scripts that run the simulation studies used in the paper
    study12/      run_sim12_n500.R, _n1000, _n2000, _n3000   (100 replicates each)
    study14/      run_sim14_n500.R, _n1000, _n2000, _n3000   (100 replicates each)
  reports/        scripts that turn the results into tables and figures
  examples/       example_one_dataset.R: all three methods on one dataset
  results/        all output goes here (empty at the start)
  install_packages.R
```

## Core functions (`R/`)

| File | Main functions |
|---|---|
| `build_graph.R` | `build_graph(p = 50, qe = 6)`: the true graphs B_0, …, B_{qe-1} |
| `sim_data.R` | `sim_data(samplesize, q, pms, nu_intercept, nu_range, diag_idx, bin_idx, seed, ...)`: data pool by rejection sampling (K(u) must be positive definite); `get_replicate(pool, n, r)`: rows (r−1)n+1 … rn; `true_precision(pool, rows)` |
| `lasso_nodewise.R` | `lasso_nodewise(y, X, nfolds = 5, lambda_rule = "lambda.min")`, `lasso_node()`, `node_design()`, `symmetrize_min()` (min-magnitude AND rule) |
| `reggmm.R` | `reggmm(y, X, alpha = 0.5, nfolds = 5, lambda_rule = "lambda.min")`, `reggmm_node()` (sparsegl; no group penalty on B_0) |
| `twostep_dggm.R` | `twostep_dggm(y, X, alpha = 0.5, nfolds = 5, lambda_rule = "lambda.min", cv_iters = 1, max_iter = 50, n_cores = 1, ...)`, `twostep_dggm_node(..., cv_all = FALSE)`; `fit_diag()`, `fit_diag_cv()` for the diagonal step |
| `evaluate.R` | `evaluate_fit(fit, pool, X)`: TPR, FPR, precision, estimation errors, diagonal; `truth_from_pool(pool)` |
| `roc.R` | `roc_all(y, X, pool, fit_twostep, alpha, L, n_cores)`, `plot_roc()` |
| `sim12_engine.R`, `sim14_engine.R` | the runners called by the study 12 and study 14 scripts |

A fit is a list with `B` (q+1 p×p matrices) and `Gamma` (p×(q+1)).

Paper settings:

- 5-fold CV with folds from `set.seed(1000 n + r)`, and λ at the CV minimum.
- α = 0.25 for RegGMM and TwoStep-DGGM.
- TwoStep-DGGM uses `cv_all = TRUE`, so it re-tunes by CV in every iteration.

## Getting started

1. Run `source("install_packages.R")` once. It installs sparsegl, glmnet, igraph and RhpcBLASctl.
2. Try `examples/example_one_dataset.R`, which simulates n = 500 under the study 12 design.

## Simulation studies in the paper (server results: studies 12 and 14)

| Study | Design | Scripts |
|---|---|---|
| 12 | qe = 6; covariates 1–5 change the edges and 6–10 the diagonal (decoupled); B_1..B_5 × 2 | `studies/study12/run_sim12_n*.R` |
| 14 | qe = 11; covariates 1–5 change the edges, 6–10 the edges and the diagonal, 11–15 the diagonal; B × 1.5 | `studies/study14/run_sim14_n*.R` |

### Studies 12 and 14 (RStudio, Windows)

1. Open a script, e.g. `studies/study12/run_sim12_n500.R`.
2. Choose Session > Set Working Directory > To Source File Location. The working directory can be either the script's folder or `dggm_code`.
3. Click Source.

Settings: n is fixed in each script, reps = 100 and cores = 100. Change `settings` at the top of the script to change them, and set `test = TRUE` for a quick check.

Output: `results/sim12_n500_results/`, packed at the end into `results/sim12_n500_results.tar.gz`.

A run that stops can simply be started again. Finished node fits are kept.

## Reports

Before running a report, put or unpack the results folders in `results/`, e.g. `results/sim12_n500_results/` … `results/sim12_n3000_results/`. Then run:

```
Rscript reports/make_report12_100.R   # -> results/report12_100/  (metrics.csv, tab_*.tex, boxplots.pdf)
Rscript reports/make_report14_100.R   # -> results/report14_100/
```

Run these from `dggm_code`, or Source them in RStudio. The 100-replicate results returned by the four computers are in `dggm/server_results/study12` and `study14`. Unpack them in `results/` with:

```
tar -xzf ../server_results/study12/sim12_n500_results.tar.gz -C results
```

The PDF reports written from those results are in `dggm/report12_100/` and `dggm/report14_100/`.

## Data pools

Each pool is generated sequentially from seed 2031, so row k is the same whatever the pool size. If a run needs more rows than the saved pool has, a larger pool is generated and saved as `data/simXX_pool_<rows>.rds`. Its first rows are identical to the saved pool.

| Pool | Rows |
|---|---|
| `sim12_pool.rds` | 10000 |
| `sim14_pool.rds` | 30000 |
