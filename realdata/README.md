# Real data: REMBRANDT glioblastoma co-expression QTL

The analysis follows Section 6 of Kim & Zhang, *High-dimensional covariance regression with application to co-expression QTL detection* (arXiv:2404.02093), and uses the same data.

## Getting the data

The raw files are **not** included in this repository. They are in the history of the authors' repository, [rakheon/SparseCovReg](https://github.com/rakheon/SparseCovReg), which removed them in commit `c8d0122`:

```bash
git clone https://github.com/rakheon/SparseCovReg.git
cd SparseCovReg
git checkout c8d0122^ -- data/GBMdata
```

Copy `data/GBMdata/` to `realdata/GBMdata/` in this repository. The underlying study is REMBRANDT (GEO accession GSE108476).

## Running the analysis

Run every script from the repository root, or set the environment variable `DGGM_ROOT` to the repository root.

1. `Rscript realdata/prepare_gbm_data.R` writes `realdata/gbm_clean.RData` (178 GBM patients, 73 genes, 120 covariates).
2. `Rscript realdata/run_gbm_analysis.R RegGMM 4` and `Rscript realdata/run_gbm_analysis.R TwoStep 16` fit the two methods and write `realdata/results/fit_<method>.rds`.
3. `Rscript realdata/summarize_gbm_analysis.R` and `Rscript realdata/compare_gbm_methods.R` write the summaries, tables and figures in `realdata/results/`.
4. `realdata/run_sensitivity_q108.R` and `compare_sensitivity_q108.R` run the sensitivity analysis without rare SNPs (`results/sens_q108/`).

The summaries in `realdata/results/` are committed; the fitted models (`*.rds`) are not.
