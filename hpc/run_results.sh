#!/bin/bash
# Runs all scripts of code_results in the right order, from the root of the
# repository. On Athene: bash hpc/submit.sh results
# On your computer:      bash hpc/run_results.sh

# joins the scenarios of the GLMM power simulations, stops here if some are missing
Rscript hpc/combine_5_glmm_power.R || exit 1

# stops here if simulations are missing, incomplete or from another DHARMa version
Rscript hpc/check_results.R || exit 1

# saves the calibrated alpha levels, needed by the scripts 3, 3c and 3d
Rscript code_results/2_glm_type1_results.R || exit 1

FAILED=""
for script in \
  1_glm_pearsonChisq_results.R \
  3_glm_power_results.R \
  3a_glm_dispersionStats_results.R \
  3b_glmBin_ntrials_results.R \
  3c_glm_power_NB_betabin_results.R \
  3d_glm_power_underdisp_results.R \
  4_glmm_pearsonChisq_results.R \
  5_glmm_power_results.R \
  5_runtime_results.R \
  6_alternative_DHARMa_GLM_results.Rmd \
  7_alternative_DHARma_glmm_results.Rmd \
  8_glmm_approxDFpearson_results.Rmd \
  9_summary_tests.R
do
  echo "##### $script"
  case $script in
    *.Rmd) Rscript -e "rmarkdown::render('code_results/$script')" ;;
    *)     Rscript "code_results/$script" ;;
  esac || FAILED="$FAILED $script"
done

rm -f Rplots.pdf   # figures printed by Rscript, all of them are also in figures/

if [ -n "$FAILED" ]; then echo "FAILED:$FAILED"; exit 1; fi
echo "All results and figures were updated."
