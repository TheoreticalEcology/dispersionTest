# Joins the scenarios of 5_glmm_power_bin.R and 5_glmm_power_pois.R (one file each in
# data/5_glmm_power) in one file per distribution and number of groups, used by code_results.
# Stops if a scenario is missing. hpc/run_results.sh runs it before the results.

library(here)

folder <- here("data", "5_glmm_power")
nScenarios <- c(binomial = 60, poisson = 55)

for (dist in names(nScenarios)) {

  # names of the files: distribution_scenario_ngroups_sampleSize_intercept.rds
  files <- list.files(folder, pattern = paste0("^", dist, "_.*rds$"))
  scenario <- as.numeric(sapply(strsplit(files, "_"), `[`, 2))
  missing <- setdiff(1:nScenarios[dist], scenario)
  if (length(missing) > 0)
    stop(dist, ": missing scenarios ", paste(missing, collapse = ","))
  files <- files[order(scenario)]

  models <- sub("\\.rds$", "", sub("^[a-z]+_[0-9]+_", "", files)) # ngroups_sampleSize_intercept
  ngroups <- sapply(strsplit(models, "_"), `[`, 1)

  for (m in c("10", "50", "100")) {
    sims <- lapply(here(folder, files[ngroups == m]), readRDS)
    out <- setNames(lapply(sims, `[[`, "out"), models[ngroups == m])

    versions <- unique(lapply(sims, `[[`, "dharma.version"))
    if (length(versions) > 1) stop(dist, ", ", m, " groups: different DHARMa versions")
    dharma.version <- versions[[1]]

    # CPU and cores of each scenario, for the runtimes
    run.info <- data.frame(model = names(out), do.call(rbind, lapply(sims, `[[`, "run.info")))

    if (dist == "binomial") {
      out.bin <- out
      save(out.bin, dharma.version, run.info,
           file = here("data", paste0("5_glmmBin_power_", m, ".Rdata")))
    } else {
      out.pois <- out
      save(out.pois, dharma.version, run.info,
           file = here("data", paste0("5_glmmPois_power_", m, ".Rdata")))
    }
  }
}
cat("Scenarios of 5_glmm_power joined.\n")
