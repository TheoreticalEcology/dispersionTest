### Dispersion Tests Project
## 
# Dez 24

library(DHARMa)
library(tidyverse)
library(here)
source(here("functions_others", "checkDHARMa.R")) # DHARMa version, see README
source(here("functions_others", "setCores.R")) # number of cores (ncores)
source(here("functions_others", "runInfo.R")) # CPU and cores (run.info), for the runtimes

# one seed for the whole script: runBenchmarks() draws from it one seed per replicate
set.seed(1003)

####################
##### Binomial #####
####################

# 1) Simulating 1000 binomial prop datasets with different sample sizes, intercepts and overdispersion. Fixing the number of trials to 10
# 2) fitting them to correct GLM models
# 5) calculating power for the dispersion tests 
#     - Pearson-chisq, 
#     - DHARMa default (simulated residuals)
#     - DHARMa refit (boostrapped Pearson residuals)


# varying parameters
overdispersion <- seq(0,1,0.10)
sampleSize = c(10,20,50,100,200,500,1000,10000)
intercept <- c(-3,-1.5,0,1.5,3)


out.bin <- list()
for (k in sampleSize){
  for (i in intercept){
    
    # function to varying sampleSize
    calculateStatistics <- function(control = 0){
      # data
      testData <- createData(overdispersion = control,
                             sampleSize = k,
                             intercept = i,
                             numGroups = 10,
                             randomEffectVariance = 0,
                             binomialTrials = 10,
                             family = binomial())
      # model
      fittedModel <-glm(cbind(observedResponse1, observedResponse0)  ~ 
                          Environment1, data = testData, family = binomial()) 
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
      # DHARMa default residuals
      out$DHA.time <- system.time({
        res <- simulateResiduals(fittedModel, seed = FALSE)
        test <- testDispersion(res, type = "DHARMa", plot = F)
      })[["elapsed"]]
      out$DHA.p.val <- test$p.value
      out$DHA.stat  <- test$statistic
      
      # DHARMa refit residuals -> bootstrapped Pearson
      out$Ref.time <- system.time({
        res <- simulateResiduals(fittedModel, seed = FALSE, refit=T)
        test <- testDispersion(res, type = "DHARMa", plot = F)
      })[["elapsed"]]
      out$Ref.p.val <- test$p.value
      out$Ref.stat  <- test$statistic
      
      return(unlist(out))
    }
    
    out <- runBenchmarks(calculateStatistics, controlValues = overdispersion,
                         nRep=1000, parallel = ncores, exportGlobal = T)
    out.bin[[paste(i, k, sep = "_")]] <- out
    # saving at each step, so that an error does not lose the finished ones
    save(out.bin, sampleSize, intercept, overdispersion, dharma.version, run.info,
         file = here("data", "3_glmBin_power.Rdata"))
  }
}


###################
##### Poisson #####
###################
# 1) Simulating 1000 Poisson datasets with different sample sizes, intercepts and overdispertion.
# 2) fitting them to correct GLM models
# 5) calculating power for the dispersion tests 
#     - Pearson-chisq, 
#     - DHARMa default (simulated residuals)
#     - DHARMa refit (boostrapped Pearson residuals)


# varying parameters
overdispersion <- seq(0,1,0.10)
sampleSize = c(10,20,50,100,200,500,1000,10000)
intercept <- c(-3,-1.5,0,1.5,3)


out.pois <- list()
for (k in sampleSize){
  for (i in intercept){
    
    # function to varying overdispersion
    calculateStatistics <- function(control = 0){
      # data
      testData <- DHARMa::createData(overdispersion = control,
                                     sampleSize = k,
                                     intercept = i,
                                     numGroups = 10,
                                     randomEffectVariance = 0,
                                     family = poisson())
      # model
      fittedModel <- stats::glm(observedResponse ~ Environment1, 
                                data = testData, family = poisson()) 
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
      # DHARMa default residuals
      out$DHA.time <- system.time({
        res <- simulateResiduals(fittedModel, seed = FALSE)
        test <- testDispersion(res, type = "DHARMa", plot = F)
      })[["elapsed"]]
      out$DHA.p.val <- test$p.value
      out$DHA.stat  <- test$statistic
      
      # DHARMa refit residuals -> bootstrapped Pearson
      out$Ref.time <- system.time({
        res <- simulateResiduals(fittedModel, seed = FALSE, refit=T)
        test <- testDispersion(res, type = "DHARMa", plot = F)
      })[["elapsed"]]
      out$Ref.p.val <- test$p.value
      out$Ref.stat  <- test$statistic
      
      return(unlist(out))
    }
    
    out <- runBenchmarks(calculateStatistics, controlValues = overdispersion,
                         nRep=1000, parallel = ncores, exportGlobal = T)
    out.pois[[paste(i, k, sep = "_")]] <- out
    # saving at each step, so that an error does not lose the finished ones
    save(out.pois, sampleSize, intercept, overdispersion, dharma.version, run.info,
         file = here("data", "3_glmPois_power.Rdata"))
  }
}
