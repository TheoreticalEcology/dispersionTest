### Dispersion Tests Project
## GLMM: type I error and power, Binomial
# One combination of number of groups, sample size and intercept = one scenario (60 in total),
# saved in its own file, so that each one can be a separate job on the HPC (see hpc/README.md).
# hpc/combine_5_glmm_power.R joins them in the files 5_glmmBin_power_10, _50 and _100.Rdata
#
#   Rscript code_simulations/5_glmm_power_bin.R            # all scenarios, one after the other
#   TASK=3 Rscript code_simulations/5_glmm_power_bin.R     # only scenario 3

library(DHARMa)
library(tidyverse)
library(here)
source(here("functions_others", "checkDHARMa.R")) # DHARMa version, see README
source(here("functions_others", "setCores.R")) # number of cores (ncores)
source(here("functions_others", "runInfo.R")) # CPU and cores (run.info), for the runtimes
library(lme4)


# varying parameters
overdispersion <- seq(0,1,0.10)
intercept <- c(-3,-1.5,0,1.5,3)
nRep = 1000

## sample size depends on ngroups
scenarios <- rbind(
  expand.grid(intercept = intercept, sampleSize = c(50,100,200,500,1000), ngroups = 10),
  expand.grid(intercept = intercept, sampleSize = c(100,200,500,1000), ngroups = 50),
  expand.grid(intercept = intercept, sampleSize = c(200,500,1000), ngroups = 100))

# one seed per scenario: runBenchmarks() draws from it one seed per replicate
drawSeeds <- function(n) replicate(n, sample.int(.Machine$integer.max, 1))
set.seed(1009); seeds10  <- drawSeeds(sum(scenarios$ngroups == 10))
set.seed(1010); seeds50  <- drawSeeds(sum(scenarios$ngroups == 50))
set.seed(1011); seeds100 <- drawSeeds(sum(scenarios$ngroups == 100))
scenarios$seed <- c(seeds10, seeds50, seeds100)

# scenarios to run: number in TASK (set by the HPC job), or all
tasks <- Sys.getenv("TASK")
if (tasks == "") tasks <- 1:nrow(scenarios) else tasks <- as.integer(tasks)

dir.create(here("data", "5_glmm_power"), showWarnings = FALSE)


#########################
##### Binomial GLMM #####
#########################

for (s in tasks) {

  m <- scenarios$ngroups[s]
  k <- scenarios$sampleSize[s]
  i <- scenarios$intercept[s]

  file <- here("data", "5_glmm_power", paste0("binomial_", paste(s, m, k, i, sep="_"), ".rds"))
  if (file.exists(file)) { # to run it again, delete the file
    message(file, " already exists, scenario ", s, " skipped")
    next
  }

  # function to varying overdispersion
  calculateStatistics <- function(control = 0){
    # data
    testData <- createData(overdispersion = control,
                           sampleSize = k,
                           intercept = i,
                           numGroups = m,
                           randomEffectVariance = 1,
                           binomialTrials = 10,
                           family = binomial())
    # model
    fittedModel <- try(glmer(cbind(observedResponse1, observedResponse0)  ~
                        Environment1 + (1|group),
                        data = testData, family = binomial()))
    # NA if the model cannot be fitted (e.g. all observations are zero)
    if (inherits(fittedModel, "try-error")) return(rep(NA, 12))
    #results
    out <- list()

    # pearson residual
    out$Pear.p.val <- testDispersion(fittedModel, plot = F,
                                     type="PearsonChisq")$p.value
    out$Pear.stat <- testDispersion(fittedModel, plot = F,
                                    type="PearsonChisq")$statistic
    # runtime (s): one call is below the resolution of the clock, so mean of 100 calls
    out$Pear.time <- system.time(for (r in 1:100)
      testDispersion(fittedModel, plot = F, type="PearsonChisq"))[["elapsed"]] / 100

    # DHARMa unconditional
    out$dhaUN.time <- system.time({
      res <- simulateResiduals(fittedModel, seed = FALSE, refit=F, simulateREs = "unconditional")
      test <- testDispersion(res, type = "DHARMa", plot = F)
    })[["elapsed"]]
    out$dhaUN.p.val <- test$p.value
    out$dhaUN.stat  <- test$statistic

    # DHARMa default conditional
    out$dhaCO.time <- system.time({
      res <- simulateResiduals(fittedModel, seed = FALSE, refit=F, simulateREs = "conditional")
      test <- testDispersion(res, type = "DHARMa", plot = F)
    })[["elapsed"]]
    out$dhaCO.p.val <- test$p.value
    out$dhaCO.stat  <- test$statistic

    # DHARMa refit conditional
    # NA if no simulated dataset can be refitted (e.g. hardly any observation is not zero)
    test <- list(p.value = NA, statistic = c(dispersion = NA))
    out$refCO.time <- system.time(try({
      res <- simulateResiduals(fittedModel, seed = FALSE, refit=T, simulateREs = "conditional")
      test <- testDispersion(res, type = "DHARMa", plot = F)
    }))[["elapsed"]]
    out$refCO.p.val <- test$p.value
    out$refCO.stat  <- test$statistic


    return(unlist(out))
  }

  out <- runBenchmarks(calculateStatistics, controlValues = overdispersion,
                       nRep = nRep, parallel = ncores, exportGlobal = T,
                       seed = scenarios$seed[s])
  # saving sim results
  saveRDS(list(out = out, dharma.version = dharma.version, run.info = run.info), file)
}
