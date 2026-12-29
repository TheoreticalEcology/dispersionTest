# Checks if the simulation files in data/ are complete and from the same DHARMa
# version. The simulations save at each step, so a job that stopped too early
# leaves a file that can be loaded but has fewer parameter combinations.
# Run at any time to see the progress: Rscript hpc/check_results.R

library(here)

# GLMM power: scenarios finished so far (hpc/combine_5_glmm_power.R joins them at the end)
files <- list.files(here("data", "5_glmm_power"), pattern = "rds$")
if (length(files) > 0) {
  for (dist in c("binomial", "poisson")) {
    all <- 1:ifelse(dist == "binomial", 60, 55)
    done <- as.numeric(sapply(strsplit(files[startsWith(files, dist)], "_"), `[`, 2))
    cat("5_glmm_power,", dist, ":", length(done), "of", length(all), "scenarios. Missing:",
        paste(setdiff(all, done), collapse = ","), "\n")
  }
  cat("\n")
}

# file, object with the results, number of elements (parameter combinations)
expected <- read.table(header = TRUE, text = "
file                              object          n
1_glmBin_pearsonChisq.Rdata       final.res.bin   100
1_glmPois_pearsonChisq.Rdata      final.res.pois  100
2_glmBin_type1.Rdata              out.bin         5
2_glmPois_type1.Rdata             out.pois        5
3_glmBin_power.Rdata              out.bin         40
3_glmPois_power.Rdata             out.pois        40
3a_glmBin_dispersionStat.Rdata    slope.bin       6
3a_glmPois_dispersionStat.Rdata   slope.pois      6
3b_glmBin_ntrials.Rdata           trial.bin       2
3c_glmBin_power_betabin.Rdata     out.bin         18
3c_glmPois_power_NB.Rdata         out.pois        24
3d_glmBin_power_underdisp.Rdata   out.bin         18
3d_glmPois_power_underdisp.Rdata  out.pois        24
4_glmmBin_pearsonChisq.Rdata      out.bin         4
4_glmmPois_pearsonChisq.Rdata     out.pois        4
5_glmmBin_power_10.Rdata          out.bin         25
5_glmmBin_power_50.Rdata          out.bin         20
5_glmmBin_power_100.Rdata         out.bin         15
5_glmmPois_power_10.Rdata         out.pois        20
5_glmmPois_power_50.Rdata         out.pois        20
5_glmmPois_power_100.Rdata        out.pois        15
6_approxPear_bin.Rdata            out.bin         18
6_approxPear_pois.Rdata           out.pois        18
7_glmmBin_alternative_power.Rdata  out.binA       39
7_glmmPois_alternative_power.Rdata out.poisA      36
8_approximateDFpearson.Rdata      out.pois        27
")

expected$done <- 0
expected$DHARMa <- "no version (old results)"

for (i in 1:nrow(expected)) {
  file <- here("data", expected$file[i])
  if (!file.exists(file)) { expected$DHARMa[i] <- "file missing"; next }
  e <- new.env()
  loaded <- try(load(file, envir = e), silent = TRUE)
  if (inherits(loaded, "try-error")) { expected$DHARMa[i] <- "file not readable"; next }
  expected$done[i] <- length(e[[expected$object[i]]])
  if (!is.null(e$dharma.version)) expected$DHARMa[i] <- paste(e$dharma.version, collapse = " ")
}

expected$ok <- expected$done == expected$n & grepl("^[0-9]", expected$DHARMa)
print(expected[, c("file", "done", "n", "DHARMa", "ok")], right = FALSE)

if (!all(expected$ok)) stop("some simulations are missing, incomplete or old (ok = FALSE)")
if (length(unique(expected$DHARMa)) > 1) stop("simulations from different DHARMa versions")
cat("\nAll simulations are complete.\n")
