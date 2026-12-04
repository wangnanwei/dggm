# dggm: covariate-dependent Gaussian graphical models

Code for the paper **High-Dimensional Covariate-Dependent Graphical Models for Evaluating Brain Connectivity Networks** (Qiong Li, Nanwei Wang, Le Zhou).

The model lets both parts of the precision matrix depend on covariates *u*: the off-diagonal entries are linear in *u*, K_jk(u) = Σ_h [B_h]_jk u_h, and the diagonal is log-linear, K_jj(u) = exp(γ_j'(1, u)). The paper compares three methods:

| Method | Diagonal | Implementation |
|---|---|---|
| **Lasso** | constant | node-wise lasso (glmnet) |
| **RegGMM** (Zhang & Li, 2023) | constant | node-wise sparse group lasso (sparsegl) |
| **TwoStep-DGGM** (proposed) | covariate-dependent | sparse group lasso for B, penalised fit for γ, alternated |

## Repository layout

| Folder | Contents |
|---|---|
| [`dggm_code/`](dggm_code) | Simulation code: core functions (`R/`), data pools (`data/`), run scripts for studies 12 and 14 (`studies/`), report scripts (`reports/`) and an example. See its [README](dggm_code/README.md). |
| [`dggm_pkg/`](dggm_pkg) | The same methods as an installable R package, `dggm` 0.1.0 (source in `dggm/`, built `dggm_0.1.0.tar.gz`, manual PDF). |
| [`report12_100/`](report12_100), [`report14_100/`](report14_100) | Results of the two simulation studies in the paper (100 replicates, n = 500 to 3000): `metrics.csv` with one row per replicate and method, LaTeX tables and PDF reports. Study 12 is Scenario 1 and study 14 is Scenario 2 in the paper. |
| [`realdata/`](realdata) | The REMBRANDT glioblastoma analysis. See its [README](realdata/README.md); the raw data are not included. |

## Quick start

```r
install.packages(c("glmnet", "sparsegl", "igraph"))
install.packages("dggm_pkg/dggm_0.1.0.tar.gz", repos = NULL, type = "source")
library(dggm)
```

or work with the scripts directly: `source("dggm_code/install_packages.R")`, then run `dggm_code/examples/example_one_dataset.R`.

## Raw simulation results

The per-replicate fits for studies 12 and 14 (8 archives, about 220 MB) are too large for the repository. They are attached to the [GitHub release](../../releases) `sim-results-v1`. Extract them into `server_results/study12/` and `server_results/study14/` to rerun the report scripts, or `dggm_code/reports/make_diag_tables.R`.

## The paper

The manuscript is written on Overleaf. Team members who need access should ask Nanwei.

## License

GPL-3; see [LICENSE](LICENSE).
