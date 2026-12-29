# Pilot job: checks the setup and measures memory and time of the most expensive
# simulations with all cores of a job. Run it before the simulations:
# bash hpc/submit.sh pilot      (results in hpc/logs/pilot.R.Rout)

library(here)
source(here("hpc", "check_setup.R")) # stops if something is missing
library(lme4)

nRep <- 30 * ncores # 30 replicates per core, so that the job runs at least 15 minutes

# highest memory use (MB) of an R process so far, on Linux
peakMemory <- function() {
  status <- readLines("/proc/self/status")
  as.numeric(gsub("[^0-9]", "", grep("VmHWM", status, value = TRUE))) / 1024
}

# GLM with n = 10000, as in 3_glm_power.R
glmLarge <- function() {
  start <- Sys.time()
  testData <- createData(sampleSize = 10000, intercept = 0, randomEffectVariance = 0,
                         binomialTrials = 10, family = binomial())
  fittedModel <- glm(cbind(observedResponse1, observedResponse0) ~ Environment1,
                     data = testData, family = binomial())
  res <- simulateResiduals(fittedModel, seed = FALSE, refit = T)
  testDispersion(res, plot = F, type = "DHARMa")
  c(seconds = as.numeric(difftime(Sys.time(), start, units = "secs")),
    MB = peakMemory(), worker = Sys.getpid())
}

# GLMM with n = 1000, as in 5_glmm_power_bin_10.R
glmmSmall <- function() {
  start <- Sys.time()
  testData <- createData(sampleSize = 1000, intercept = 0, numGroups = 10,
                         randomEffectVariance = 1, binomialTrials = 10, family = binomial())
  fittedModel <- glmer(cbind(observedResponse1, observedResponse0) ~ Environment1 + (1|group),
                       data = testData, family = binomial())
  res <- simulateResiduals(fittedModel, seed = FALSE, refit = T, simulateREs = "conditional")
  testDispersion(res, plot = F, type = "DHARMa")
  c(seconds = as.numeric(difftime(Sys.time(), start, units = "secs")),
    MB = peakMemory(), worker = Sys.getpid())
}

for (test in c("glmLarge", "glmmSmall")) {
  out <- runBenchmarks(get(test), nRep = nRep, parallel = ncores, exportGlobal = T, seed = 1)
  sims <- out$simulations
  MB <- tapply(sims$MB, sims$worker, max)       # highest value of each worker
  cat("\n#####", test, "\n")
  cat("seconds per replicate (mean):", round(mean(sims$seconds), 1), "\n")
  cat("MB per worker (mean, max):", round(mean(MB)), round(max(MB)), "\n")
  # + 15 % reserve
  cat(ifelse(test == "glmLarge", "MB_LARGE", "MB_SMALL"), "for hpc/submit.sh:",
      ceiling(mean(MB) * 1.15 / 50) * 50, "\n")
}
