## =====================================================================
## Study 14 engine -- do not run this file directly.
## It is sourced by run_sim14_n500.R, run_sim14_n1000.R, run_sim14_n2000.R and run_sim14_n3000.R,
## which set `settings` (n, reps, cores, out, test).
##
## Design (three covariate groups, balanced scaling), as in the paper's study 14:
##   p = 50, q = 100; graph build_graph(p = 50, qe = 11) after set.seed(2031)
##   (100 population edges in B_0; 105 covariate edges on covariates 1-10);
##   B_0 x 1.5 and B_1..B_10 x 1.5 (off-diagonal elements);
##   covariates 1-5 change the edges only, 6-10 the edges and the diagonal, 11-15 the diagonal
##   only (K_jj(u) = exp(0.6 + sum_{h=6}^{15} nu_jh u_h), nu_jh = +/-U(0.25, 0.5)), 16-100 nothing;
##   binary (Bernoulli 0.5): covariates 1, 3, 6, 8, 11, 13, 17 and even numbers 16-100; others U(-1, 1).
##   Data pool from seed 2031; replicate r of size n uses pool rows (r-1)n+1 ... rn. The pool is
##   generated sequentially, so row k is the same whatever the pool size: the first 30000 rows
##   are the pool of the paper (data/sim14_pool.rds).
##   Methods: Lasso, RegGMM, TwoStep-DGGM; 5-fold CV with folds from set.seed(1000 n + r);
##   lambda at the CV minimum; alpha = 0.25; TwoStep re-tunes lambda and lambda3 in every iteration.
## Every (replicate, method, node) fit is one job on a PSOCK cluster with load balancing; each
## finished fit is saved in <out>/nodes/, so running the script again continues where it stopped.
## At the end the results folder is packed into <out>.tar.gz (send this file back).
## =====================================================================

cfg <- list(
  seed       = 2031,
  p = 50, qe = 11, q = 100,
  pool_size  = 30000,
  pool_file  = file.path("data", "sim14_pool.rds"),
  n_values   = NA,                    # set from the script (one sample size)
  n_rep      = NA,
  alpha_grid = c(0.25, 0.5, 0.75),
  nfolds     = 5,
  n_cores    = NA,                    # set from the script
  out_dir    = NA,                    # set from the script
  diag_idx   = 6:15,                  # covariates that drive the diagonal
  nu_intercept = 0.6,
  nu_range   = c(0.25, 0.5),
  twostep_alpha = 0.25,               # fixed alpha for TwoStep-DGGM
  reggmm_alpha  = 0.25,               # fixed alpha for RegGMM
  bin_idx    = c(1, 3, 6, 8, 11, 13, 17, seq(16, 100, 2)),  # 50 binary covariates
  b_scale    = 1.5,                   # multiplies B_1..B_10 (off-diagonal covariate effects)
  b0_scale   = 1.5,                   # multiplies B_0 (off-diagonal population network)
  lambda_rule = "lambda.min"          # CV minimum
)

## ---- apply the settings of the calling script ----
if (!exists("settings") || !is.list(settings)) stop("run one of the scripts run_sim14_n500.R, ..., not this file")
S <- settings
test_mode <- isTRUE(S$test)
cfg$n_cores  <- max(1L, as.integer(S$cores))
cfg$n_values <- as.integer(S$n)
cfg$n_rep    <- as.integer(S$reps)
cfg$out_dir  <- if (test_mode) file.path(dirname(S$out), sprintf("test_n%d", cfg$n_values)) else S$out
if (length(cfg$n_values) != 1 || is.na(cfg$n_values) || cfg$n_values < 50 || is.na(cfg$n_rep) || cfg$n_rep < 1)
  stop("settings: n must be one sample size (>= 50) and reps a positive integer")
need_rows <- cfg$n_values * cfg$n_rep
if (need_rows > cfg$pool_size) {         # larger pool from the same seed (first 30000 rows unchanged)
  cfg$pool_size <- need_rows
  cfg$pool_file <- file.path("data", sprintf("sim14_pool_%d.rds", need_rows))
}
cat("Study 14: n =", cfg$n_values, "; replicates =", cfg$n_rep, ";", cfg$n_cores, "workers ; output folder:",
    cfg$out_dir, if (test_mode) "(TEST)", "\n")

files <- file.path("R", c("build_graph.R", "sim_data.R", "lasso_nodewise.R", "reggmm.R",
                         "twostep_dggm.R", "evaluate.R"))
for (f in files) source(f)
dir.create(cfg$out_dir, showWarnings = FALSE)
logf <- file.path(cfg$out_dir, "log.txt")
logmsg <- function(...) cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), sprintf(...), "\n",
                            file = logf, append = TRUE)
done_flag <- file.path(cfg$out_dir, "done.flag")
if (file.exists(done_flag)) file.remove(done_flag)

## ---- Windows helper: keep the PC awake and stop Windows from throttling R ----
## Every 60 s a hidden PowerShell loop (1) asks Windows not to sleep, (2) turns off
## power throttling ("Efficiency mode") for all Rscript/Rterm processes, so the background
## workers can use the performance cores, and (3) writes free memory to mem_log.txt.
## It stops when this R process ends or done.flag appears. No power settings are changed.
keep_awake <- function(pid, flag, dir) {
  memlog <- normalizePath(file.path(dir, "mem_log.txt"), winslash = "\\", mustWork = FALSE)
  if (.Platform$OS.type != "windows") return(invisible(FALSE))
  flag <- normalizePath(flag, winslash = "\\", mustWork = FALSE)
  ps1 <- file.path(dir, "keep_awake.ps1")
  writeLines(c(
    '$sig = \'[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint f);\'',
    '$t = Add-Type -MemberDefinition $sig -Name Pwr -Namespace KeepAwake -PassThru',
    '$code = @"',
    'using System; using System.Runtime.InteropServices;',
    'public static class PT {',
    '  [StructLayout(LayoutKind.Sequential)] public struct S { public uint Version; public uint ControlMask; public uint StateMask; }',
    '  [DllImport("kernel32.dll")] public static extern IntPtr OpenProcess(uint a, bool b, int pid);',
    '  [DllImport("kernel32.dll")] public static extern bool SetProcessInformation(IntPtr h, int cls, ref S info, uint size);',
    '  [DllImport("kernel32.dll")] public static extern bool CloseHandle(IntPtr h);',
    '}',
    '"@',
    'Add-Type -TypeDefinition $code',
    sprintf('while ((Get-Process -Id %d -ErrorAction SilentlyContinue) -and -not (Test-Path \'%s\')) {', pid, flag),
    '  [void]$t::SetThreadExecutionState([uint32]2147483649)   # ES_CONTINUOUS | ES_SYSTEM_REQUIRED',
    '  foreach ($p in Get-Process -Name Rscript, Rterm -ErrorAction SilentlyContinue) {',
    '    try { if ($p.PriorityClass -ne "Normal") { $p.PriorityClass = "Normal" } } catch {}',
    '    $h = [PT]::OpenProcess(0x0200, $false, $p.Id)',
    '    $s = New-Object PT+S; $s.Version = 1; $s.ControlMask = 1; $s.StateMask = 0',
    '    [void][PT]::SetProcessInformation($h, 4, [ref]$s, 12)',
    '    [void][PT]::CloseHandle($h)',
    '  }',
    '  $os = Get-CimInstance Win32_OperatingSystem',
    '  $ws = (Get-Process -Name Rscript, Rterm -ErrorAction SilentlyContinue | Measure-Object WorkingSet64 -Sum).Sum',
    sprintf('  Add-Content -Path \'%s\' -Value ("{0} free_GB={1:N1} total_GB={2:N1} R_GB={3:N1} R_procs={4}" -f (Get-Date -Format "yyyy-MM-dd HH:mm:ss"), ($os.FreePhysicalMemory/1MB), ($os.TotalVisibleMemorySize/1MB), ($ws/1GB), @(Get-Process -Name Rscript, Rterm -ErrorAction SilentlyContinue).Count)', memlog),
    '  Start-Sleep -Seconds 60',
    '}',
    '[void]$t::SetThreadExecutionState([uint32]2147483648)     # ES_CONTINUOUS: back to normal'), ps1)
  system2("powershell", c("-NoProfile", "-WindowStyle", "Hidden", "-ExecutionPolicy", "Bypass",
                          "-File", shQuote(normalizePath(ps1, winslash = "\\"))), wait = FALSE)
  invisible(TRUE)
}
keep_awake(Sys.getpid(), done_flag, cfg$out_dir)


## ---- true model and data pool (made once, reused on restart) ----
if (file.exists(cfg$pool_file)) {
  pool <- readRDS(cfg$pool_file)
} else {
  cat("Generating the data pool", cfg$pool_file, "(", cfg$pool_size, "rows; a few minutes) ...\n")
  set.seed(cfg$seed)
  graph <- build_graph(p = cfg$p, qe = cfg$qe)
  for (h in seq_len(cfg$qe)) {                  # scale B_0 (b0_scale) and B_1..B_10 (b_scale), keep diagonals
    dg <- diag(graph$precisionmatrix[[h]])
    graph$precisionmatrix[[h]] <- graph$precisionmatrix[[h]] * (if (h == 1) cfg$b0_scale else cfg$b_scale)
    diag(graph$precisionmatrix[[h]]) <- dg
  }
  pool <- sim_data(cfg$pool_size, q = cfg$q, pms = graph$precisionmatrix,
                   seed = cfg$seed, verbose = FALSE, diag_idx = cfg$diag_idx,
                   nu_intercept = cfg$nu_intercept, nu_range = cfg$nu_range,
                   bin_idx = cfg$bin_idx)
  pool$graph_seed <- cfg$seed
  dir.create(dirname(cfg$pool_file), showWarnings = FALSE)
  saveRDS(pool, cfg$pool_file)
}
writeLines(cfg$pool_file, file.path(cfg$out_dir, "pool_file.txt"))   # read by the report script
need <- max(cfg$n_values) * cfg$n_rep
if (nrow(pool$y) < need) stop(sprintf("pool has %d rows, %d needed", nrow(pool$y), need))
logmsg("start: pool %d rows (acceptance %.3f), edges per graph: %s, %d cores",
       nrow(pool$y), pool$accept_rate,
       paste(sapply(pool$pms, function(m) sum(m[upper.tri(m)] != 0)), collapse = "/"),
       cfg$n_cores)
Xe <- pool$X[, seq_len(cfg$qe - 1), drop = FALSE]
logmsg("effective covariates (binary: %s): means %s; sds %s; nu intercept %.2f, |nu| range %.2f-%.2f",
       paste(intersect(seq_len(cfg$qe - 1), pool$bin_idx), collapse = ","),
       paste(sprintf("%.2f", colMeans(Xe)), collapse = " "),
       paste(sprintf("%.2f", apply(Xe, 2, sd)), collapse = " "),
       pool$nu[1, 1], min(abs(pool$nu[, -1])), max(abs(pool$nu[, -1])))
Xd <- pool$X[, pool$diag_idx, drop = FALSE]
logmsg("diagonal covariates %s (binary: %s): means %s; sds %s; median sd of log K_jj %.2f",
       paste(pool$diag_idx, collapse = ","), paste(intersect(pool$diag_idx, pool$bin_idx), collapse = ","),
       paste(sprintf("%.2f", colMeans(Xd)), collapse = " "), paste(sprintf("%.2f", apply(Xd, 2, sd)), collapse = " "),
       stats::median(apply(cbind(1, Xd) %*% t(pool$nu), 2, stats::sd)))

## ---- one small data file per replicate (the workers read only the replicate they need) ----
rep_dir <- file.path(cfg$out_dir, "data_reps")
dir.create(rep_dir, showWarnings = FALSE)
rep_data_file <- function(r) file.path(rep_dir, sprintf("rep_r%03d.rds", r))
for (r in seq_len(cfg$n_rep)) if (!file.exists(rep_data_file(r)))
  saveRDS(get_replicate(pool, n = cfg$n_values, r = r), rep_data_file(r))

## ---- node-level parallelism: every (replicate, method, node) fit is one job ----
## All cores stay busy even when there are fewer replicates than cores. Each job uses
## exactly the folds the sequential code would use (set.seed(1000 * n + r), then
## sample(...)), so results are identical to fitting one replicate per core.
## Each finished job is saved in <out_dir>/nodes/, so a restart skips it.
node_dir <- file.path(cfg$out_dir, "nodes")
dir.create(node_dir, showWarnings = FALSE)
reps <- expand.grid(r = seq_len(cfg$n_rep), n = cfg$n_values)
methods <- c("TwoStep", "RegGMM", "Lasso")          # slowest first (load balancing)
tasks <- expand.grid(j = seq_len(cfg$p), rep = seq_len(nrow(reps)), method = methods,
                     stringsAsFactors = FALSE)
tasks$n <- reps$n[tasks$rep]; tasks$r <- reps$r[tasks$rep]
tasks <- tasks[order(-tasks$n, match(tasks$method, methods), tasks$r, tasks$j), ]   # biggest jobs first
tasks$file <- file.path(node_dir, sprintf("%s_n%d_r%03d_j%02d.rds", tasks$method,
                                          tasks$n, tasks$r, tasks$j))
rep_files <- file.path(cfg$out_dir, sprintf("n%d_r%03d.rds", tasks$n, tasks$r))
todo <- which(!file.exists(tasks$file) & !file.exists(rep_files))
if (test_mode) {                       # quick check: smallest n, replicate 1, node 1, all three methods
  todo <- intersect(todo, which(tasks$n == min(cfg$n_values) & tasks$r == 1 & tasks$j == 1))
}
logmsg("%d node jobs to run (%d replicates x %d methods x %d nodes) on %d cores; alpha = %.2f (RegGMM) and %.2f (TwoStep), TwoStep CV in every iteration; lambda rule %s; B_0 scaled by %.2f, B_1..B_%d by %.2f",
       length(todo), nrow(reps), length(methods), cfg$p, cfg$n_cores, cfg$reggmm_alpha, cfg$twostep_alpha,
       cfg$lambda_rule, cfg$b0_scale, cfg$qe - 1, cfg$b_scale)

.rep_cache <- new.env()
node_job <- function(i) {
  tk <- tasks[i, ]
  if (!identical(.rep_cache$r, tk$r)) {          # read this replicate's data (cached per worker)
    .rep_cache$ds <- readRDS(rep_data_file(tk$r)); .rep_cache$r <- tk$r }
  ds <- .rep_cache$ds
  set.seed(1000 * tk$n + tk$r)
  foldid <- sample(rep_len(seq_len(cfg$nfolds), tk$n))
  t0 <- proc.time()[["elapsed"]]
  fit <- tryCatch(switch(tk$method,
    Lasso   = lasso_node(ds$y, ds$X, tk$j, foldid = foldid, lambda_rule = cfg$lambda_rule),
    RegGMM  = reggmm_node(ds$y, ds$X, tk$j, alpha = cfg$reggmm_alpha, foldid = foldid,
                          lambda_rule = cfg$lambda_rule),
    TwoStep = twostep_dggm_node(ds$y, ds$X, tk$j, alpha = cfg$twostep_alpha, foldid = foldid,
                                cv_all = TRUE, lambda_rule = cfg$lambda_rule)),
    error = function(e) e)
  if (inherits(fit, "error")) return(paste("ERROR", tk$method, tk$n, tk$r, tk$j, conditionMessage(fit)))
  fit$path <- NULL
  fit$time <- proc.time()[["elapsed"]] - t0
  saveRDS(fit, tk$file)
  tk$file
}

if (length(todo)) {
  if (cfg$n_cores > parallel::detectCores())
    warning(sprintf("cores = %d but this computer has %d logical processors", cfg$n_cores, parallel::detectCores()))
  cat("Starting", cfg$n_cores, "worker processes ...\n")
  cl <- parallel::makeCluster(cfg$n_cores, setup_strategy = "sequential")
  cat("Running", length(todo), "node fits; progress: number of files in", node_dir, "\n")
  parallel::clusterCall(cl, function(wd, files) {
    setwd(wd); for (f in files) source(f)
    if (requireNamespace("RhpcBLASctl", quietly = TRUE)) RhpcBLASctl::blas_set_num_threads(1)
    NULL }, getwd(), files)
  parallel::clusterEvalQ(cl, .rep_cache <- new.env())
  parallel::clusterExport(cl, c("cfg", "tasks", "node_job", "rep_dir", "rep_data_file"))   # no data pool sent
  out <- parallel::parLapplyLB(cl, todo, function(i) node_job(i), chunk.size = 1)
  parallel::stopCluster(cl)
  errs <- grep("^ERROR", unlist(out), value = TRUE)
  if (length(errs)) logmsg("errors: %s", paste(unique(errs), collapse = " | "))
}
logmsg("all node jobs finished")
if (test_mode) {
  tt <- do.call(rbind, lapply(tasks$file[todo], function(f) { x <- readRDS(f)
    data.frame(file = basename(f), nonzero = sum(x$beta != 0), minutes = round(x$time / 60, 1)) }))
  print(tt); logmsg("test finished"); print(utils::sessionInfo())
  cat("\nTest finished without errors.\n")
} else {

  ## ---- assemble each replicate, evaluate, save n<n>_r<r>.rds (same format as before) ----
  assemble <- function(res, method, p, q) {
    B_raw <- replicate(q + 1, matrix(0, p, p), simplify = FALSE)
    for (jj in seq_len(p)) {
      s <- if (method == "TwoStep") 1 else res[[jj]]$sigma_jj
      for (h in seq_len(q + 1))
        B_raw[[h]][jj, -jj] <- -s * res[[jj]]$beta[(h - 1) * (p - 1) + seq_len(p - 1)]
    }
    get <- function(nm) vapply(res, function(x) as.numeric(x[[nm]]), numeric(1))
    if (method == "TwoStep") {
      list(B = lapply(B_raw, symmetrize_min), B_raw = B_raw,
           Gamma = t(vapply(res, `[[`, numeric(q + 1), "gamma")),
           lambda = get("lambda"), lambda3 = get("lambda3"), alpha = get("alpha"),
           n_iter = get("n_iter"), converged = as.logical(get("converged")))
    } else {
      sig <- get("sigma_jj")
      list(B = lapply(B_raw, symmetrize_min), B_raw = B_raw, sigma_jj = sig,
           Gamma = cbind(log(sig), matrix(0, p, q)), lambda = get("lambda"),
           alpha = if (method == "RegGMM") get("alpha") else NULL)
    }
  }
  for (k in seq_len(nrow(reps))) {
    n <- reps$n[k]; r <- reps$r[k]
    f <- file.path(cfg$out_dir, sprintf("n%d_r%03d.rds", n, r))
    if (file.exists(f)) next
    nf <- function(m) file.path(node_dir, sprintf("%s_n%d_r%03d_j%02d.rds", m, n, r, seq_len(cfg$p)))
    if (!all(file.exists(unlist(lapply(methods, nf))))) { logmsg("replicate n=%d r=%d incomplete", n, r); next }
    ds <- get_replicate(pool, n = n, r = r)
    fits <- list(); times <- c()
    for (m in c("Lasso", "RegGMM", "TwoStep")) {
      res <- lapply(nf(m), readRDS)
      nm <- if (m == "TwoStep") "TwoStep-DGGM" else m
      fits[[nm]] <- assemble(res, m, cfg$p, cfg$q)
      times[nm] <- sum(vapply(res, `[[`, numeric(1), "time"))   # one-core equivalent time
    }
    res <- sapply(fits, function(fit) evaluate_fit(fit, pool = pool, X = ds$X))
    res <- rbind(res, time_sec = times[colnames(res)])
    ts <- fits$`TwoStep-DGGM`
    saveRDS(list(n = n, r = r, results = res,
                 alpha = list(RegGMM = fits$RegGMM$alpha, TwoStep = ts$alpha),
                 twostep = list(n_iter = ts$n_iter, converged = ts$converged,
                                Gamma = ts$Gamma, lambda3 = ts$lambda3)), f)
    logmsg("done n=%d r=%d (TwoStep converged %d/%d)", n, r, sum(ts$converged), length(ts$converged))
  }
  logmsg("all replicates assembled")

  ## ---- summary: mean (SE) over replicates ----
  rf <- list.files(cfg$out_dir, pattern = "^n[0-9]+_r[0-9]+\\.rds$", full.names = TRUE)
  long <- do.call(rbind, lapply(rf, function(f) {
    x <- readRDS(f)
    data.frame(n = x$n, r = x$r, criterion = rep(rownames(x$results), ncol(x$results)),
               method = rep(colnames(x$results), each = nrow(x$results)),
               value = as.vector(x$results))
  }))
  summ <- aggregate(value ~ n + method + criterion, data = long,
                    FUN = function(v) c(mean = mean(v), se = stats::sd(v) / sqrt(length(v)),
                                        reps = length(v)))
  summ <- do.call(data.frame, summ)
  utils::write.csv(summ, file.path(cfg$out_dir, "summary.csv"), row.names = FALSE)
  logmsg("summary written: %s", file.path(cfg$out_dir, "summary.csv"))
  file.create(done_flag)   # marks a finished run
  unlink(rep_dir, recursive = TRUE)   # per-replicate data files are no longer needed (re-made if run again)

  ## ---- information about this computer (saved in the results folder) ----
  cpu <- tryCatch(if (.Platform$OS.type == "windows")
      system2("powershell", c("-NoProfile", "-Command", shQuote("(Get-CimInstance Win32_Processor).Name")), stdout = TRUE)
    else system("grep -m1 'model name' /proc/cpuinfo", intern = TRUE), error = function(e) Sys.getenv("PROCESSOR_IDENTIFIER"))
  mem <- tryCatch(if (.Platform$OS.type == "windows")
      system2("powershell", c("-NoProfile", "-Command", shQuote("[math]::Round((Get-CimInstance Win32_ComputerSystem).TotalPhysicalMemory/1GB)")), stdout = TRUE)
    else NA, error = function(e) NA)
  writeLines(c(paste("computer:", Sys.info()[["nodename"]]), paste("CPU:", paste(trimws(cpu), collapse = "; ")),
               paste("logical processors:", parallel::detectCores()), paste("memory (GB):", paste(mem, collapse = " ")),
               paste("workers used:", cfg$n_cores), paste("sample size:", cfg$n_values), paste("replicates:", cfg$n_rep),
               "", utils::capture.output(utils::sessionInfo())),
             file.path(cfg$out_dir, "machine_info.txt"))

  ## ---- pack the results into one file to send back ----
  pack <- paste0(cfg$out_dir, ".tar.gz")
  cat("Packing the results into", pack, "...\n")
  owd_ <- setwd(dirname(cfg$out_dir))     # archive holds <out>/... without the parent folder
  utils::tar(basename(pack), files = basename(cfg$out_dir), compression = "gzip", tar = "internal")
  setwd(owd_)
  logmsg("results packed: %s (%.0f MB)", pack, file.size(pack) / 1e6)
  cat("\nSend this one file back:", normalizePath(pack), "\n")
  cat("\nStudy 14 (n =", cfg$n_values, ") finished. Results in", cfg$out_dir, "\n")
}
