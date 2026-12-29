### Dispersion Tests Project
## Melina Leite
# Dez 26

# Runtime of the dispersion tests in GLMs and GLMMs. The runtimes are measured in the
# power simulations (columns *.time, in seconds): 3_glm_power.R and 5_glmm_power_bin.R, _pois.R
#   Pearson chi-squared: one call of the test (mean of 100 calls)
#   simulation-based and bootstrap tests: simulateResiduals() + the test
# The time to fit the model is not included.

library(tidyverse)
library(here)
library(cowplot)
theme_set(theme_cowplot())
source(here("functions_others", "plotColors.R"))

# files with the runtimes
files <- c("3_glmBin_power", "3_glmPois_power",
           paste0("5_glmmBin_power_", c(10, 50, 100)),
           paste0("5_glmmPois_power_", c(10, 50, 100)))

# names of the tests; in GLMs there are no random effects, so the DHARMa default (DHA)
# is shown together with the conditional simulations, the default for GLMMs in this study
test.names <- c(Pear.time = "Chi-squared Pearson",
                DHA.time = "sim-based variance", dhaCO.time = "sim-based variance",
                dhaUN.time = "unconditional sim-based variance",
                Ref.time = "param. boot. Pearson", refCO.time = "param. boot. Pearson")
test.colors <- setNames(col.tests[c(1, 4, 3, 2)], unique(test.names))

# runtimes of one file, one row per dataset and test
readTimes <- function(file) {
  e <- new.env()
  load(here("data", paste0(file, ".Rdata")), envir = e)
  out <- if (is.null(e$out.bin)) e$out.pois else e$out.bin
  if (!"Pear.time" %in% names(out[[1]]$simulations))
    stop(file, " has no runtimes: run its simulation script again")
  glm <- startsWith(file, "3_")
  # names of the list: GLM intercept_sampleSize, GLMM ngroups_sampleSize_intercept
  params <- if (glm) c("intercept", "sampleSize") else c("ngroups", "sampleSize", "intercept")
  times <- map_dfr(out, ~ select(.x$simulations, controlValues, replicate, ends_with(".time")),
          .id = "model") %>%
    separate(model, params, sep = "_", convert = TRUE) %>%
    pivot_longer(ends_with(".time"), names_to = "test", values_to = "time_s") %>%
    mutate(test = factor(test.names[test], levels = unique(test.names)),
           distribution = ifelse(is.null(e$out.bin), "Poisson", "Binomial"),
           model = if (glm) "GLM" else paste0("GLMM, ", ngroups, " groups")) %>%
    rename(overdispersion = controlValues)
  list(times = times, run.info = e$run.info)
}

# summary of one file: all intercepts and overdispersion levels together
# (NA: datasets whose model could not be fitted)
sumTimes <- function(times) {
  times %>%
    filter(!is.na(time_s)) %>%
    group_by(distribution, model, sampleSize, test) %>%
    summarise(n = n(), mean = mean(time_s), median = median(time_s),
              q05 = quantile(time_s, 0.05), q95 = quantile(time_s, 0.95),
              max = max(time_s), .groups = "drop")
}

# one file at a time: all runtimes together (millions of rows) would need too much memory
times.sum <- list()
run.infos <- list()
for (file in files) {
  res <- readTimes(file)
  times.sum[[file]] <- sumTimes(res$times)
  run.infos[[file]] <- res$run.info
  if (file == "5_glmmPois_power_100") times.pois100 <- res$times # for the last figure
}
times.sum <- bind_rows(times.sum) %>%
  mutate(model = factor(model, levels = c("GLM", paste("GLMM,", c(10, 50, 100), "groups"))))

# Were all simulations made on the same type of CPU, with the same number of cores?
# If not, compare the runtimes only among tests, not among models or distributions.
(run.infos <- bind_rows(run.infos, .id = "file"))
if (nrow(distinct(run.infos, cpu, cores)) > 1)
  warning("The simulations were made on different CPUs or numbers of cores")


## Summary ####

print(times.sum, n = Inf)
write_csv(times.sum, here("data", "5_runtime_summary.csv"))


## Figure: all models and sample sizes ####

ggplot(times.sum, aes(x = sampleSize, y = median, col = test)) +
  geom_errorbar(aes(ymin = q05, ymax = q95), width = 0, alpha = 0.6) +
  geom_line() + geom_point() +
  scale_x_log10() +
  scale_y_log10(labels = scales::label_number(drop0trailing = TRUE)) +
  scale_color_manual(values = test.colors) +
  facet_grid(distribution ~ model) +
  xlab("Sample size") + ylab("Runtime (seconds)") +
  theme(panel.background = element_rect(color = "black"),
        legend.position = "bottom", legend.title = element_blank()) +
  guides(color = guide_legend(nrow = 2, byrow = TRUE))
ggsave(here("figures", "5_runtime_all.pdf"), width = 12, height = 7)


## Figure: one GLMM scenario ####
# Poisson, n = 1000, 100 groups, intercept 0, overdispersion 0.5

one <- times.pois100 %>%
  filter(sampleSize == 1000, intercept == 0, near(overdispersion, 0.5), !is.na(time_s),
         test != "unconditional sim-based variance") %>%
  droplevels()
(med <- one %>% group_by(test) %>%
    summarise(mean = mean(time_s), median = median(time_s), max = max(time_s)))

one %>%
  ggplot(aes(x=test, y=time_s)) + 
  scale_y_log10()+
  geom_hline(yintercept = c(0.1,1,10), col="gray", linetype="dashed")+
  ggbeeswarm::geom_quasirandom() +
  stat_summary( geom = "crossbar", fun=median, col="red", ) +
  # median labels (seconds) placed above each group
  annotate("text", x=1:3, y=med$max * 2,
           label=paste("median =", signif(med$median, 2), "s"), col="red")+
  xlab("Dispersion test") +
  ylab("Runtime (seconds)")+
  theme(panel.background = element_rect(color="black"))
ggsave(here("figures", "5_glmm_runtime_test.pdf"), height = 6, width=6.5)
