# Number of cores for the parallel runs: runBenchmarks(parallel = ncores).
# On the HPC, hpc/run_script.pbs sets NCORES to the cores reserved for the job
# (detectCores() would take all cores of the node, also those of other users).
# On other computers: all cores but one. To choose, e.g.: Sys.setenv(NCORES = 4)
# The results do not depend on the number of cores (one seed per replicate).
ncores <- as.integer(Sys.getenv("NCORES", unset = parallel::detectCores() - 1))

# runBenchmarks() reads parallel = 1 as TRUE, i.e. it would use all cores
if (is.na(ncores) || ncores < 2) stop("NCORES must be a number >= 2")
