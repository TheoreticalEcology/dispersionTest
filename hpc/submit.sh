#!/bin/bash
# Submits the scripts of the repository as PBS jobs on Athene, one job per script.
#
#   conda activate r_env
#   bash hpc/submit.sh check_setup            # 1) test job (minutes)
#   bash hpc/submit.sh all                    # 2) all simulations, then all results
#
#   bash hpc/submit.sh 3_glm_power 8_glmm_approxDFpearson   # only these scripts
#   bash hpc/submit.sh results                              # only the results
#   DRYRUN=1 bash hpc/submit.sh all                         # only show the jobs

QUEUE=hartig
PPN=24        # cores per job, all on ONE node: not more than the cores of a node

cd "$(dirname "$0")/.." || exit 1      # root of the repository

if [ $# -eq 0 ]; then sed -n '2,10p' hpc/submit.sh; exit 1; fi
if [ -z "$DRYRUN" ] && [ ! -x "$CONDA_PREFIX/bin/Rscript" ]; then
  echo "Rscript not found in the conda environment. First: conda activate r_env"; exit 1
fi

for name in "$@"; do
  case $name in check_setup|all|results) ;;
    *) if [ ! -f "code_simulations/$name.R" ]; then echo "No script code_simulations/$name.R"; exit 1; fi ;;
  esac
done

SELECTED=" $* "
SIM_JOBS=""   # job IDs of the simulations, the results wait for them

# job <script> <cores> <memory> <walltime> [other options of qsub]
job() {
  local script=$1 ppn=$2 mem=$3 walltime=$4; shift 4
  # job names: start with a letter, at most 15 characters
  local name=s$(basename "${script%.*}" | sed -E 's/glmm?_//; s/power_//' | cut -c1-14)
  local cmd=(qsub -q $QUEUE -N "$name" -l "nodes=1:ppn=$ppn,mem=$mem,walltime=$walltime"
             -j oe -o "$PWD/hpc/logs/$name.pbs.log" -v "SCRIPT=$script,CONDA_PREFIX=$CONDA_PREFIX"
             "$@" hpc/run_script.pbs)
  if [ -n "$DRYRUN" ]; then echo "${cmd[@]}"; JOBID="ID_$name"
  else JOBID=$("${cmd[@]}") || { echo "qsub failed for $script. The jobs above ARE submitted: submit only the missing ones."; exit 1; }
       echo "$JOBID  $script"; fi
}

# sim <simulation script> <cores> <memory> <walltime>: submits it if selected
sim() {
  case "$SELECTED" in *" $1 "*|*" all "*) ;; *) return ;; esac
  job "code_simulations/$1.R" "$2" "$3" "$4"
  SIM_JOBS=$SIM_JOBS:$JOBID
}

case "$SELECTED" in *" check_setup "*) job hpc/check_setup.R $PPN 20gb 00:30:00 ;; esac

#   script                            cores  memory walltime
sim 1_glm_pearsonChisq                $PPN   32gb    72:00:00
sim 2_glm_type1                       $PPN   40gb    72:00:00
sim 3_glm_power                       $PPN   40gb    96:00:00
sim 3a_glm_dispersionStats            $PPN   20gb    48:00:00
sim 3b_glmBin_ntrials                 $PPN   20gb    48:00:00
sim 3c_glm_power_NB_betabin           $PPN   20gb    48:00:00
sim 3d_glm_power_underdisp            $PPN   20gb    48:00:00
sim 4_glmm_pearsonChisq               $PPN   20gb    48:00:00
sim 5_glmm_power_bin_10               $PPN   20gb   240:00:00
sim 5_glmm_power_bin_50               $PPN   20gb   240:00:00
sim 5_glmm_power_bin_100              $PPN   20gb   240:00:00
sim 5_glmm_power_pois_10              $PPN   20gb   240:00:00
sim 5_glmm_power_pois_50              $PPN   20gb   240:00:00
sim 5_glmm_power_pois_100             $PPN   20gb   240:00:00
sim 5_glmm_runtime_tests              8      8gb     48:00:00   # nCores <- 7 in the script
sim 6_alternative_DHARMa              $PPN   20gb    48:00:00
sim 7_alternative_DHARma_glmm_power   $PPN   20gb    48:00:00
sim 8_glmm_approxDFpearson            $PPN   20gb    48:00:00

# results: start only when all simulations submitted above finished without error
case "$SELECTED" in *" results "*|*" all "*)
  if [ -n "$SIM_JOBS" ]; then job hpc/run_results.sh 1 16gb 24:00:00 -W "depend=afterok$SIM_JOBS"
  else job hpc/run_results.sh 1 16gb 24:00:00; fi ;;
esac
