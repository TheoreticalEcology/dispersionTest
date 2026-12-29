### Dispersion Tests Project
## 
# mar 26

library(DHARMa)
library(tidyverse)
library(here)
source(here("functions_others", "checkDHARMa.R")) # DHARMa version, see README
source(here("functions_others", "setCores.R")) # number of cores (ncores)
source(here("functions_others", "runInfo.R")) # CPU and cores (run.info), for the runtimes

# one seed for the whole script: runBenchmarks() draws from it one seed per replicate
set.seed(1014)
library(lme4)


# varying parameters
overdispersion <- seq(0,1,0.10)
intercept <- c(-3,-1.5,0,1.5,3) # reinclude -3
## sample size depend on ngroups (see it within the loop)
ngroups <- 100 # 10, 50 and 100
nRep = 1000


#########################
##### Poisson GLMM #####
#########################


out.pois <- list()
#load(here("data", "5_glmmPois_power.Rdata")) # loading out.pois

for(m in ngroups){
  
  if(m == 10) sampleSize <- c(50,100,200,500,1000)
  if(m == 50) sampleSize <- c(100,200,500,1000) 
  if(m == 100) sampleSize <- c(200,500,1000)
  
  # if(m ==10) intercept <- c(-1.5,0,1.5,3) # exclude -3 for m=10 (doesn't work)
  
  for (k in sampleSize){
    
    for (i in intercept){
      
      # function to varying sampleSize
      calculateStatistics <- function(control = 0){
        # data
        testData <- createData(overdispersion = control,
                               sampleSize = k,
                               intercept = i,
                               numGroups = m,
                               randomEffectVariance = 1,
                               family = poisson())
        # model
        fittedModel <- try(glmer(observedResponse  ~ 
                               Environment1 + (1|group),
                             data = testData, family = poisson()))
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
        out$refCO.time <- system.time({
          res <- simulateResiduals(fittedModel, seed = FALSE, refit=T, simulateREs = "conditional")
          test <- testDispersion(res, type = "DHARMa", plot = F)
        })[["elapsed"]]
        out$refCO.p.val <- test$p.value
        out$refCO.stat  <- test$statistic
        
        
        return(unlist(out))
      }
      
      out <- runBenchmarks(calculateStatistics, controlValues = overdispersion,
                           nRep=nRep, parallel = ncores, exportGlobal = T)
      out.pois[[length(out.pois) + 1]] <- out
      names(out.pois)[length(out.pois)] <- paste(m, k, i, sep="_")
      # saving sim results
      save(out.pois, dharma.version, run.info, file=here("data","5_glmmPois_power_100.Rdata"))
    }
  }
}




