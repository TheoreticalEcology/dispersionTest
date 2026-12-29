### Dispersion Tests Project
## 
# Feb 25

library(DHARMa)
library(here)
source(here("functions_others", "checkDHARMa.R")) # DHARMa version, see README
source(here("functions_others", "setCores.R")) # number of cores (ncores)

# one seed for the whole script: runBenchmarks() draws from it one seed per replicate
set.seed(1016)
library(lme4)


# functions for the alternative
getP <- function(simulated, observed, alternative, plot = FALSE, ...){

  if(alternative == "greater") p = mean(simulated >= observed)
  if(alternative == "less") p = mean(simulated <= observed)
  if(alternative == "two.sided") p = min(min(mean(simulated <= observed), mean(simulated >= observed) ) * 2,1)

  if(plot == T){
    hist(simulated, xlim = range(simulated, observed), col = "lightgrey", main = "Distribution of test statistic \n grey = simulated, red = observed", ...)
    abline(v = mean(simulated), col = 1, lwd = 2)
    abline(v = observed, col = "red", lwd = 2)
  }

  return(p)
}

getApproximatePearson <- function(simulationOutput, alternative = c("two.sided","greater", "less"), plot = T, ...){

  expectedSD = apply(simulationOutput$simulatedResponse, MARGIN = 1, sd)
  noSimVar = expectedSD == 0
  expectedSD[noSimVar] = sd(c(rep(0, simulationOutput$nSim - 1),1))

  # centre as in testDispersion() of DHARMa >= 0.6.0 (#663): fittedPredictedResponse
  # excludes the random effects, but the conditional simulations include them, so
  # differences between groups would count as overdispersion. The centre is the average
  # of the fitted values and the mean of the observed and simulated data.
  centre <- (simulationOutput$fittedPredictedResponse +
               rowMeans(cbind(simulationOutput$observedResponse,
                              simulationOutput$simulatedResponse))) / 2
  spread <- function(x) sum(((x - centre) / expectedSD)^2)
  out = testGeneric(simulationOutput, summary = spread, alternative = alternative, methodName = "DHARMa nonparametric dispersion test via sd of residuals fitted vs. simulated", plot = plot, ...)
  names(out$statistic) = "dispersion"
  out$noSimVar = noSimVar
  out$expectedSD = expectedSD
  out$resPA = simulationOutput$fittedResiduals / expectedSD
  return(out)
} 



# testing the alternative for DHARMa disp test

# varying parameters
overdispersion <- seq(0,1,0.10)
intercept <- c(-1.5,0,1.5)
## sample size depend on ngroups (see it within the loop)
ngroups <- c(10, 50, 100)
nRep = 1000


out.binA <- list()
#load(here("data", "7_glmmBin_alternative_power.Rdata")) # loading out.bin

for(m in ngroups){

  if(m == 10) sampleSize <- c(20,50,100,200,500,1000) # 10,000 excluded
  if(m == 50) sampleSize <- c(100,200,500,1000) # 10,000 excluded
  if(m == 100) sampleSize <- c(200,500,1000) # 10,000 excluded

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
                               binomialTrials = 10,
                               family = binomial())
        # model
        fittedModel <- try(glmer(cbind(observedResponse1, observedResponse0)  ~
                               Environment1 + (1|group),
                             data = testData, family = binomial()))
        # NA if the model cannot be fitted (e.g. all observations are zero)
        if (inherits(fittedModel, "try-error")) return(rep(NA, 3))
        #results
        out <- list()

        # Alternative DHARMa test - CONDITIONAL
        simulationOutput <- simulateResiduals(fittedModel, seed = FALSE, simulateREs = "conditional")
        alterna <- getApproximatePearson(simulationOutput, "two.sided", plot = F)
        out$Alt.p <- alterna$p.value
        out$Alt.stat <- alterna$statistic
        out$prop.zero <- sum(alterna$noSimVar)/length(alterna$noSimVar)


        return(unlist(out))
      }

      out <- runBenchmarks(calculateStatistics, controlValues = overdispersion,
                           nRep = nRep, parallel = ncores, exportGlobal = T)
      out.binA[[length(out.binA) + 1]] <- out
      names(out.binA)[length(out.binA)] <- paste(m, k, i, sep="_")
      # saving sim results
      save(out.binA, dharma.version, file=here("data","7_glmmBin_alternative_power.Rdata"))
    }
  }
}

######################-#
##### Poisson GLMM #####
#####################-##

out.poisA <- list()
#load(here("data", "7_glmmPois_alternative_power.Rdata")) # loading out.pois

for(m in ngroups){

  if(m == 10) sampleSize <- c(50,100,200,500,1000) # 20, 10,000 excluded
  if(m == 50) sampleSize <- c(100,200,500,1000) # 10,000 excluded
  if(m == 100) sampleSize <- c(200,500,1000) # 10,000 excluded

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
        if (inherits(fittedModel, "try-error")) return(rep(NA, 3))
        #results
        out <- list()

        # Alternative DHARMa test
        simulationOutput <- simulateResiduals(fittedModel, seed = FALSE, simulateREs = "conditional")
        alterna <- getApproximatePearson(simulationOutput, "two.sided", plot = F)
        out$Alt.p <- alterna$p.value
        out$Alt.stat <- alterna$statistic
        out$prop.zero <- sum(alterna$noSimVar)/length(alterna$noSimVar)

        return(unlist(out))
      }

      out <- runBenchmarks(calculateStatistics, controlValues = overdispersion,
                           nRep=nRep, parallel = ncores, exportGlobal = T)
      out.poisA[[length(out.poisA) + 1]] <- out
      names(out.poisA)[length(out.poisA)] <- paste(m, k, i, sep="_")
      # saving sim results
      save(out.poisA, dharma.version, file=here("data","7_glmmPois_alternative_power.Rdata"))
    }
  }
}
