## =====================================================================
## Simulation study 14, sample size n = 1000  (100 replicates, 100 cores)
##
## How to run (Windows, RStudio):
##   1. Open this file in RStudio (folder dggm_code/studies/study14).
##   2. Session > Set Working Directory > To Source File Location (or to the dggm_code folder;
##      both work), or edit the setwd() line below.
##   3. First time on this computer only: run  source("install_packages.R")
##   4. Click "Source" (top right of the editor), or press Ctrl+Shift+S.
##      Leave RStudio open until the console says "finished". The computer is kept awake
##      automatically while the simulation runs.
##   If the run is interrupted (restart, power cut, RStudio closed), just run this file again:
##   finished fits are kept and it continues where it stopped.
## Output: folder dggm_code/results/sim14_n1000_results; at the end the script packs it into
##         results/sim14_n1000_results.tar.gz -> send only this one file back.
## =====================================================================

# setwd("C:/path/to/dggm_code")     # <-- only needed if you did not do step 2

## ---- working directory: the dggm_code folder (works from dggm_code or this file's folder) ----
for (d_ in c(".", "..", file.path("..", ".."))) if (file.exists(file.path(d_, "R", "sim_data.R"))) { setwd(d_); break }
if (!file.exists(file.path("R", "sim_data.R")))
  stop("Set the working directory to the dggm_code folder (Session > Set Working Directory > Choose Directory).")
dir.create("results", showWarnings = FALSE)

settings <- list(
  n     = 1000,                    # sample size of this script
  reps  = 100,                   # number of replications
  cores = 100,                   # number of worker processes (cores) on this computer
  out   = file.path("results", "sim14_n1000_results"), # output folder
  test  = FALSE                  # TRUE = quick check (3 node fits, a few minutes) instead of the full run
)

source(file.path("R", "sim14_engine.R"))
