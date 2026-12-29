# Dispersion tests in generalised linear mixed-effects models: a methods comparison and practical guide for ecologists

Data and code for the simulations and analyses of the study "Dispersion tests in generalised linear mixed-effects models: a methods comparison and practical guide for ecologists".

**An example HTML file of the different dispersion tests available using the DHARMa package is shown in "docs/index.html"**.

## Folders

| Folder | Content |
|---|---|
| `code_simulations` | simulation scripts; all settings are in `simulation_design_table.md` |
| `code_results` | results and figures from the simulations |
| `data` | simulation results (`.Rdata`) and summary tables (`.csv`) |
| `figures` | figures saved by the scripts |
| `functions_others` | auxiliary functions used in the simulations and results |
| `code_manuscript` | example figures (Fig. 1, Box 1) and test functions of Table 1 of the manuscript |
| `case_studies` | data and analyses of the case studies |
| `literature_review` | code and list of reviewed papers for Box 2 and supplementary material S1 |
| `hpc` | scripts to run everything on the HPC cluster (PBS), see [hpc/README.md](hpc/README.md) |
| `docs` | tutorial on dispersion tests with DHARMa |

## Simulations

The number at the start of the name is the same for the simulation script, its results script (`*_results`), its data and its figures.

| Script | Content |
|---|---|
| `1_glm_pearsonChisq` | GLM: distribution of the Pearson statistic |
| `2_glm_type1` | GLM: type I error |
| `3_glm_power` | GLM: power, overdispersion as Gaussian noise on the linear predictor (DHARMa default) |
| `3a_glm_dispersionStats` | GLM: effect of the slope on the dispersion statistics and power |
| `3b_glmBin_ntrials` | GLM: effect of the number of trials (binomial) |
| `3c_glm_power_NB_betabin` | GLM: power, overdispersion as negative binomial (Poisson) and beta-binomial (binomial) |
| `3d_glm_power_underdisp` | GLM: power, underdispersion (Conway-Maxwell-Poisson and -binomial) |
| `4_glmm_pearsonChisq` | GLMM: Pearson chi-squared test |
| `5_glmm_power_*` | GLMM: type I error and power, one script per distribution (`_bin`, `_pois`). Each parameter combination is saved in its own file; `hpc/combine_5_glmm_power.R` joins them |
| `6_alternative_DHARMa` | GLM: alternative simulation-based test |
| `7_alternative_DHARma_glmm_power` | GLMM: alternative simulation-based test |
| `8_glmm_approxDFpearson` | GLMM: approximate degrees of freedom for the Pearson test |

The runtime of each test is measured in the simulations of `3_glm_power` and `5_glmm_power_*` (columns `*.time`, in seconds). `code_results/5_runtime_results.R` makes the summary and the figures.

`code_results/9_summary_tests.R` makes the summary figure of the tests and needs no simulation.

## How to run

Run all scripts from the root of the repository (open `dispersionTest.Rproj`). The packages for the simulations and results are listed in [hpc/README.md](hpc/README.md); the scripts in `code_manuscript`, `case_studies` and `literature_review` need other packages, listed in each script.

The simulation scripts require the development version of DHARMa (0.6.0), including the reproducible parallel runs of `runBenchmarks()` proposed in [florianhartig/DHARMa#705](https://github.com/florianhartig/DHARMa/pull/705):

```r
remotes::install_github("florianhartig/DHARMa/DHARMa", ref = "c25c5ad")
```

The scripts stop if DHARMa is older or does not have these reproducible runs (`functions_others/checkDHARMa.R`), and the results are saved with the DHARMa version used (`dharma.version`).

The number of cores is set in `functions_others/setCores.R`. It does not change the results.

Some scripts use the results of others, so all results should come from the same DHARMa version and be produced in this order:

1. all scripts in `code_simulations` (independent of each other);
2. `code_results/2_glm_type1_results.R`, which saves the calibrated alpha levels (`data/2_callibrated_alphaLevels.Rdata`) used by the results of scripts `3`, `3c` and `3d`;
3. the other scripts in `code_results` (`3b`, `3c` and `3d` also use the simulations of script `3`; `3c` those of `3d`; `7` and `8` those of script `5`; `5_runtime_results.R` those of `3` and `5`).

Step 1 takes thousands of core hours, most of them in the scripts `5_glmm_power_*`. On the HPC, `bash hpc/submit.sh all` submits everything in this order. `bash hpc/run_results.sh` runs only steps 2 and 3, after joining the files of `5_glmm_power_*` and checking that the simulations are complete.

## Changes since version 0.9

- New simulations: overdispersion with negative binomial and beta-binomial data (`3c`) and underdispersion (`3d`).
- All simulations use DHARMa 0.6.0, with seeds that make the parallel runs reproducible.
- The six scripts `5_glmm_power_*` (distribution x number of groups) are now two (one per distribution), with the same code. Each parameter combination has its own seed and file, so that they can run as separate jobs.
- Runtime of the tests measured in all scenarios of `3_glm_power` and `5_glmm_power_*`, instead of a separate script with one GLMM scenario.
- Number of cores in one file (`functions_others/setCores.R`), and new folder `hpc`.
- The scripts of the manuscript figures and Table 1 moved from `functions_others` to `code_manuscript`.
- GLMM simulations: a dataset whose model cannot be fitted (e.g. all observations are zero) gives `NA` instead of stopping the script.
- Corrected legend in `figures/5_glmmBin_dispersionStatsALL.pdf` (parametric bootstrap was labelled as chi-squared Pearson).
- Script `8`: the corrected degrees of freedom now use the estimates of the fitted model (`functions_others/approximateDFpearson.R`). Before, they were calculated with random parameter values.
