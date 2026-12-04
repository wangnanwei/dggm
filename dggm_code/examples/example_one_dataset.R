## =====================================================================
## Example: fit Lasso, RegGMM and TwoStep-DGGM to ONE simulated dataset and evaluate them.
## Uses the study 12 design (data/sim12_pool.rds) and the settings of the paper:
##   5-fold CV, lambda at the CV minimum, alpha = 0.25 (sparse group lasso),
##   TwoStep-DGGM re-tunes lambda and lambda3 by CV in every iteration (cv_all = TRUE).
## Run time for n = 500: Lasso and RegGMM a few minutes; TwoStep-DGGM about 10-30 minutes on
## 1 core (it uses n_cores worker processes, one node per process).
## Open in RStudio and Source, with the working directory dggm_code or this file's folder.
## =====================================================================
for (d_ in c(".", "..")) if (file.exists(file.path(d_, "R", "sim_data.R"))) { setwd(d_); break }
for (f in c("build_graph.R", "sim_data.R", "lasso_nodewise.R", "reggmm.R", "twostep_dggm.R", "evaluate.R"))
  source(file.path("R", f))

pool <- readRDS(file.path("data", "sim12_pool.rds"))   # true model + 10000 simulated rows
ds   <- get_replicate(pool, n = 500, r = 1)            # rows 1-500 = replicate 1 of n = 500
n_cores <- max(1, parallel::detectCores() - 2)

fits <- list(); times <- c()
set.seed(1); times["Lasso"]   <- system.time(fits$Lasso   <- lasso_nodewise(ds$y, ds$X))[["elapsed"]]
set.seed(1); times["RegGMM"]  <- system.time(fits$RegGMM  <- reggmm(ds$y, ds$X, alpha = 0.25))[["elapsed"]]
set.seed(1); times["TwoStep"] <- system.time(fits$TwoStep <- twostep_dggm(ds$y, ds$X, alpha = 0.25,
                                               cv_all = TRUE, n_cores = n_cores))[["elapsed"]]

## evaluation criteria (TPR, FPR, precision, estimation errors, ...), one column per method
res <- sapply(fits, function(f) evaluate_fit(f, pool = pool, X = ds$X))
res <- rbind(res, time_sec = times[colnames(res)])
print(round(res, 4))
dir.create("results", showWarnings = FALSE)
saveRDS(list(fits = fits, results = res), file.path("results", "example_one_dataset.rds"))
