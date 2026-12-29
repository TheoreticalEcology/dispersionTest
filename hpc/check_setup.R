# Checks if everything needed for the simulations and results is installed, and
# if runBenchmarks() works in parallel. On Athene it is the first part of the pilot job.

packages <- c("DHARMa", "lme4", "tidyverse", "here", "glmmrBase", # simulations
              "ggbeeswarm", "cowplot", "patchwork",               # figures
              "rmarkdown", "rmdformats")                          # results 6, 7 and 8
installed <- sapply(packages, requireNamespace, quietly = TRUE)
print(installed)
if (!all(installed)) stop("missing packages: ", toString(packages[!installed]))

if (!rmarkdown::pandoc_available()) stop("pandoc is missing (needed for the .Rmd files)")

library(DHARMa)
library(here)
source(here("functions_others", "checkDHARMa.R"))
source(here("functions_others", "setCores.R"))
print(dharma.version)

if (file.access(here("data"), 2) != 0) stop("no permission to write in data/")

# small parallel run: must give the same as without parallel
testFunction <- function(control = 0) {
  testData <- createData(sampleSize = 50, overdispersion = control,
                         randomEffectVariance = 0, family = poisson())
  fittedModel <- glm(observedResponse ~ Environment1, data = testData, family = poisson())
  testDispersion(fittedModel, plot = F, type = "PearsonChisq")$p.value
}
out.par <- runBenchmarks(testFunction, controlValues = c(0, 1), nRep = 20, seed = 1,
                         parallel = ncores, exportGlobal = T)
out.seq <- runBenchmarks(testFunction, controlValues = c(0, 1), nRep = 20, seed = 1)
if (!isTRUE(all.equal(out.par$simulations, out.seq$simulations)))
  stop("parallel and sequential runs are different")

cat("\nEverything is ready for the simulations.", ncores, "cores used in this test.\n")
