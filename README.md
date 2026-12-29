# Dispersion tests in generalised linear mixed-effects models: a methods comparison and practical guide for ecologists

Data and code for the simulations and analyses of the study "Dispersion tests in generalised linear mixed-effects models: a methods comparison and practical guide for ecologists".

Case studies data and analysis are in "case_studies" folder.

Simulations were done sequentially with the scripts in "code_simulations". 

The simulation scripts require the development version of DHARMa (0.6.0), including the reproducible parallel runs of `runBenchmarks()` proposed in [florianhartig/DHARMa#705](https://github.com/florianhartig/DHARMa/pull/705):

```r
remotes::install_github("florianhartig/DHARMa/DHARMa", ref = "c25c5ad")
```

The scripts stop if this version is not installed (`functions_others/checkDHARMa.R`), and the results are saved with the DHARMa version used (`dharma.version`).

Simulations results were stored in "data".

Some scripts use the results of others, so all results should come from the same DHARMa version and be produced in this order:

1. all scripts in "code_simulations" (independent of each other);
2. `code_results/2_glm_type1_results.R`, which saves the calibrated alpha levels (`data/2_callibrated_alphaLevels.Rdata`) used by the `3_glm_power*` results;
3. the other scripts in "code_results" (`3_glm_power_underdisp` and `3b` also use the simulations of script `3_glm_power`; `7` and `8` those of script `5`).

Results and figures were generated using the scripts in "code_results", and the figures were saved in "figures". 

In "functions_others" there are auxiliary functions used during simulations or results and example figures presented in the study manuscript.

Literature review code and list of reviewed papers for Box 2 and supplementary material S1 are in "literature_review".

**An example HTML file of the different dispersion tests available using the DHARMa packag is shown in "docs/index.html"**.

