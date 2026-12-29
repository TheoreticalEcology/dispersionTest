### Dispersion Tests Project
## Reproducible replacement for DHARMa::runBenchmarks()
#
# DHARMa::runBenchmarks(parallel = TRUE) creates a PSOCK cluster without
# seeding the workers, so set.seed() in the main session does not make
# parallel simulations reproducible. This function does the same job (same
# arguments, and the same output elements used in code_results/: $simulations,
# with the columns "replicate" and "controlValues", and $time) but seeds the
# workers with parallel::clusterSetRNGStream().
#
# seed = NULL (default): the seed is drawn from the RNG of the main session, so a
# single set.seed() at the top of a simulation script makes every call
# reproducible, as long as the calls happen in the same order.
#
# Note: results depend on the number of cores, because the RNG streams are
# assigned per worker. Keep 'parallel' fixed to reproduce a run exactly.

runBenchmarksSeeded <- function(calculateStatistics, controlValues = NULL,
                                nRep = 10, parallel = FALSE,
                                exportGlobal = FALSE, seed = NULL) {
  start_time <- Sys.time()
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1)
  ctrl <- if (is.null(controlValues)) list(NULL) else as.list(controlValues)

  # one task per replicate and control value
  tasks <- expand.grid(replicate = seq_len(nRep), j = seq_along(ctrl))
  runTask <- function(t) {
    cv <- ctrl[[tasks$j[t]]]
    if (is.null(cv)) calculateStatistics() else calculateStatistics(cv)
  }

  if (isFALSE(parallel)) {
    set.seed(seed)
    res <- lapply(seq_len(nrow(tasks)), runTask)
  } else {
    cores <- if (isTRUE(parallel) || identical(parallel, "auto")) {
      parallel::detectCores() - 1
    } else if (is.numeric(parallel)) parallel else stop("wrong argument to parallel")
    message("parallel, ", cores, " cores, seed ", seed)
    cl <- parallel::makeCluster(cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterSetRNGStream(cl, seed)
    loadedPackages <- .packages()
    if (exportGlobal) parallel::clusterExport(cl, ls(envir = .GlobalEnv),
                                              envir = .GlobalEnv)
    parallel::clusterExport(cl, c("calculateStatistics", "ctrl", "tasks",
                                  "loadedPackages"), envir = environment())
    parallel::clusterEvalQ(cl, for (p in loadedPackages)
      library(p, character.only = TRUE))
    res <- parallel::parLapply(cl, seq_len(nrow(tasks)), runTask)
  }

  sims <- data.frame(do.call(rbind, res))
  sims$replicate <- tasks$replicate
  sims$controlValues <- if (is.null(controlValues)) "N" else controlValues[tasks$j]

  out <- list(controlValues = if (is.null(controlValues)) "N" else controlValues,
              simulations = sims,
              time = Sys.time() - start_time,
              nReplicates = nRep,
              seed = seed)
  out
}
