### Dispersion Tests Project
## Melina Leite
# Sep 26

set.seed(1)
library(DHARMa)
library(tidyverse)
library(here)
source(here("functions_others", "checkDHARMa.R")) # DHARMa version, see README
library(lme4)
library(parallel)
library(cowplot)
theme_set(theme_cowplot())

# calculating runtime for GLMM tests:

# parametric pearson 
# nonparametric pearson
# simulation-based response variance - conditional

# tests take a while to run, if you want to use the saved results load the file:
# load(here("data", "5_glmmm_runtime_test.Rdata"))
# and skip the "Parallelize" block and the save() below



# parameters
overdispersion <- 0.5
intercept <- 0
sampleSize = 1000
ngroups <- 100 
nRep = 1000

# paralell
nCores <- 7

# function to run one simulation
run_sim <- function(i) {
  # generating data
  testData <- createData(overdispersion = overdispersion,
                         sampleSize = sampleSize,
                         intercept = intercept,
                         numGroups = ngroups,
                         randomEffectVariance = 1,
                         family = poisson())
  
  # adjusting model
  fittedModel <- glmer(observedResponse ~ Environment1 + (1 | group),
                       data = testData, family = poisson())
  
  # measuring runtime
  # the Pearson chi2 test uses only the fitted model, no simulated residuals.
  # One call takes < 1 ms, below the resolution of system.time(), so we time
  # 100 calls and divide by 100.
  paramP <- system.time(for (r in 1:100)
    testDispersion(fittedModel, plot = FALSE, type = "PearsonChisq"))[3] / 100
  
  nonparamP <- system.time(testDispersion(simulateResiduals(fittedModel, seed = FALSE,
                                                            refit = TRUE),
                                          plot = FALSE, type = "DHARMa"))[3]
  
  simbased <- system.time(testDispersion(simulateResiduals(fittedModel, seed = FALSE,
                                                           refit = FALSE),
                                         plot = FALSE, type = "DHARMa"))[3]
  
  # return results
  return(c(paramP = paramP, nonparamP = nonparamP, simbased = simbased))
}

# Parallelize: cluster 
cl <- makeCluster(nCores)
clusterSetRNGStream(cl, 1) # set.seed() above does not reach the workers
clusterEvalQ(cl, {
  library(lme4)
  library(DHARMa)
})
clusterExport(cl, c("createData", "overdispersion", "intercept", "sampleSize", "ngroups"))

# run simulations in parallel
results_list <- parLapply(cl, 1:nRep, run_sim)

# end cluster
stopCluster(cl)

# Combine results in data.frame
times <- as.data.frame(do.call(rbind, results_list)) %>%
  pivot_longer(1:3, names_to = "test", values_to = "time_s") %>%
  mutate(test = fct_recode(test, `Chi-squared Pearson` = "paramP.elapsed", 
                           `param. boot. Pearson` ="nonparamP.elapsed", 
                           `sim-based variance`="simbased.elapsed")) %>%
  mutate(test = fct_relevel(test, "Chi-squared Pearson","sim-based variance",
                            "param. boot. Pearson"))
save(times, dharma.version, file=here("data", "5_glmmm_runtime_test.Rdata"))


# stats
times %>% group_by(test) %>% summarise(mean = mean(time_s))
(med <- times %>% group_by(test) %>%
    summarise(median = median(time_s), max = max(time_s)))

# plot runtime
times %>%
  ggplot(aes(x=test, y=time_s)) + 
  scale_y_log10()+
  geom_hline(yintercept = c(0.1,1,10), col="gray", linetype="dashed")+
  ggbeeswarm::geom_quasirandom() +
  stat_summary( geom = "crossbar", fun=median, col="red", ) +
  # median labels computed from the data (were hard-coded before)
  # median labels (seconds) placed above each group
  annotate("text", x=1:3, y=med$max * 2,
           label=paste("median =", signif(med$median, 2), "s"), col="red")+
  xlab("Dispersion test") +
  ylab("Runtime (seconds)")+
  theme(panel.background = element_rect(color="black"))
ggsave(here("figures", "5_glmm_runtime_test.pdf"), height = 6, width=6.5)
