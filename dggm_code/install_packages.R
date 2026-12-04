## Install the R packages needed by run_sim15.R (run once on the server).
## make_tables15.R needs only base R.
pkgs <- c("sparsegl", "glmnet", "igraph", "RhpcBLASctl")
new <- setdiff(pkgs, rownames(installed.packages()))
if (length(new)) install.packages(new, repos = "https://cloud.r-project.org")
for (p in pkgs) cat(sprintf("%-12s %s\n", p, as.character(packageVersion(p))))
