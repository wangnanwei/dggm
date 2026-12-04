## lapply over nodes, optionally on a PSOCK cluster (works on Windows).
## Workers load the installed dggm namespace (same library paths as the master).
node_apply <- function(nodes, FUN, n_cores = 1, ...) {
  args <- list(...)       # passed as a list: an argument named X must not clash with lapply's X
  run1 <- function(j, f_, a_) do.call(f_, c(list(j), a_))
  if (n_cores <= 1) return(lapply(nodes, run1, f_ = FUN, a_ = args))
  cl <- parallel::makeCluster(n_cores)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl, function(lib) {
    .libPaths(lib); suppressPackageStartupMessages(loadNamespace("dggm")); NULL }, .libPaths())
  parallel::parLapplyLB(cl, nodes, run1, f_ = FUN, a_ = args)
}
