## =====================================================================
## SMALL / PILOT RUN -- Simulation study 14 (paper Scenario 2)
##
##   p = 50, q = 100, Scenario 2 design (see R/sim14_engine.R header)
##   sample sizes n = 1000 and 2000
##   5 replications per sample size
##   methods: Lasso, RegGMM, TwoStep-DGGM (identical settings to the 100-rep study)
##
## This is a genuine new run: it calls the study 14 engine twice, once per n.
## The seeds, data pool rows and CV folds are the same as the published
## 100-replicate run, so replicates 1-5 here reproduce replicates 1-5 of that
## run (they are NOT new random draws).
##
## How to run (from the dggm_code folder):
##   Rscript studies/study14/run_sim14_rep5.R
## or open the file in RStudio, set the working directory to dggm_code and Source it.
##
## Optional environment variable: DGGM_CORES (default min(12, detectCores())).
## Output (per sample size, no existing 100-rep results are overwritten):
##   results/sim14_n1000_rep5_results/   and   results/sim14_n2000_rep5_results/
##   each with nodes/, n<n>_r<r>.rds, summary.csv, log.txt, and a .tar.gz.
## A combined 5-replicate report is produced by:
##   Rscript reports/make_report14_rep5.R
## =====================================================================

## ---- working directory: the dggm_code folder ----
for (d_ in c(".", "..", file.path("..", ".."))) if (file.exists(file.path(d_, "R", "sim_data.R"))) { setwd(d_); break }
if (!file.exists(file.path("R", "sim_data.R")))
  stop("Set the working directory to the dggm_code folder (Session > Set Working Directory > Choose Directory).")
dir.create("results", showWarnings = FALSE)

n_values <- c(1000, 2000)
n_rep    <- 5L
cores    <- as.integer(Sys.getenv("DGGM_CORES", unset = as.character(min(12L, parallel::detectCores()))))
if (is.na(cores) || cores < 1L) cores <- 1L

cat("Scenario 2 pilot: p = 50, q = 100; n =", paste(n_values, collapse = ", "),
    ";", n_rep, "replicates each;", cores, "workers\n")

for (nn in n_values) {
  out <- file.path("results", sprintf("sim14_n%d_rep5_results", nn))
  done <- file.path(out, "done.flag")
  if (file.exists(done)) {
    cat("n =", nn, "already finished (", done, "exists); skipping.\n", sep = "")
    next
  }
  ## The pilot folders were pre-filled with replicates 1-5 of the completed server run.
  ## Their node fits would make the engine skip every job -> refuse to call that a fresh run.
  if (file.exists(file.path(out, "SOURCE.txt")) && Sys.getenv("DGGM_ALLOW_REUSE", "0") != "1")
    stop(sprintf(paste0("%s contains reused server fits (see SOURCE.txt).\n",
                        "For a genuinely fresh run, delete that folder first, or set ",
                        "DGGM_ALLOW_REUSE=1 if you only want to re-assemble/report."), out))
  cat("\n========== n =", nn, "==========\n")
  settings <- list(
    n     = nn,
    reps  = n_rep,
    cores = cores,
    out   = out,
    test  = FALSE
  )
  source(file.path("R", "sim14_engine.R"))   # engine uses one sample size per call
}

cat("\nBoth sample sizes finished. Now run:  Rscript reports/make_report14_rep5.R\n")
