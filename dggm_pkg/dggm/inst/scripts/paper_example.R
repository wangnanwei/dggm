## Example: one replicate of simulation study 12 with the dggm package.
## Run time for n = 500: Lasso ~1-2 min, RegGMM a few min, TwoStep-DGGM ~10-30 min on 1 core.
library(dggm)

pool <- paper_pool(12)                 # true model + 10000 rows (seed 2031), as in the paper
ds   <- get_replicate(pool, n = 500, r = 1)

## all three methods with the paper settings, evaluated against the truth
out <- paper_fit(pool, n = 500, r = 1, n_cores = max(1, parallel::detectCores() - 2))
round(out$results, 4)

## the fitted TwoStep-DGGM model
fit <- out$fits$`TwoStep-DGGM`
fit                                    # summary
head(edges(fit))                       # selected edge terms [B_h]_jk (h = 0: population)
K1 <- precision_matrix(fit, ds$X[1, ]) # estimated K(u) of subject 1

## your own data: y = n x p responses, X = n x q covariates
## fit <- twostep_dggm(y, X, alpha = 0.25, cv_all = TRUE, n_cores = 8)
