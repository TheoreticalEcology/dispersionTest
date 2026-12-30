#!/bin/bash
# Submits the scripts of the repository as PBS jobs on Athene, one job per script.
#
#   conda activate dispersionTest
#   bash hpc/submit.sh pilot                  # 1) test job: setup, memory and speed
#   bash hpc/submit.sh all                    # 2) all simulations, then all results
#
#   bash hpc/submit.sh 3_glm_power 8_glmm_approxDFpearson   # only these scripts
#   bash hpc/submit.sh results                              # only the results
#   TASKS=3,17 bash hpc/submit.sh 5_glmm_power_bin        # only these scenarios
#   DRYRUN=1 bash hpc/submit.sh all                         # only show the jobs

QUEUE=hartig
PPN=24        # cores per job, all on ONE node: not more than the cores of a node (24)
# Memory per R process in MB: each core runs one, plus the main R session. Athene asks for at least 80 % use of the requested memory:
# use the values given by the pilot job.
MB_LARGE=800  # scripts with n = 10000
MB_SMALL=400  # all others (script 8 needs more, see below)
MB_RESULTS=1500 # results job (needs about 2 GB in total)

cd "$(dirname "$0")/.." || exit 1      # root of the repository

if [ $# -eq 0 ]; then sed -n '2,11p' hpc/submit.sh; exit 1; fi
if [ -z "$DRYRUN" ] && [ ! -x "$CONDA_PREFIX/bin/Rscript" ]; then
  echo "Rscript not found in the conda environment. First: conda activate dispersionTest"; exit 1
fi
if [ -z "$DRYRUN" ] && [ "$CONDA_DEFAULT_ENV" = base ]; then   # (base) is active after login
  echo "The active environment is (base). First: conda activate dispersionTest"; exit 1
fi

if [ -n "$TASKS" ]; then
  case "$*" in 5_glmm_power_bin|5_glmm_power_pois) ;;
    *) echo "TASKS works only with 5_glmm_power_bin or 5_glmm_power_pois, one at a time"; exit 1 ;;
  esac
fi
for name in "$@"; do
  case $name in pilot|all|results) ;;
    *) if [ ! -f "code_simulations/$name.R" ]; then echo "No script code_simulations/$name.R"; exit 1; fi ;;
  esac
done

SELECTED=" $* "
SIM_JOBS=""   # job IDs of the simulations, the results wait for them
ARRAY_JOBS="" # the same for the job arrays

# job <script> <cores> <MB per process> <walltime> [other options of qsub]
job() {
  local script=$1 ppn=$2 mem=$((($2 + 1) * $3))mb walltime=$4; shift 4
  # job names: start with a letter, at most 15 characters
  local name=s$(basename "${script%.*}" | sed -E 's/glmm?_//; s/power_//' | cut -c1-14)
  # run_script.pbs with the resources: the queue serial needs them inside the script
  local pbs=hpc/logs/$name.pbs
  { echo "#!/bin/bash"
    echo "#PBS -l nodes=1:ppn=$ppn"
    echo "#PBS -l mem=$mem,walltime=$walltime"
    tail -n +2 hpc/run_script.pbs; } > "$pbs"
  local cmd=(qsub -q $QUEUE -N "$name"
             -j oe -o "$PWD/hpc/logs/$name.pbs.log" -v "SCRIPT=$script,R_ENV_DIR=$CONDA_PREFIX"
             "$@" "$pbs")
  if [ -n "$DRYRUN" ]; then grep "#PBS -l" "$pbs"; echo "${cmd[@]}"; JOBID="ID_$name"
  else JOBID=$("${cmd[@]}") || { echo "qsub failed for $script. The jobs above ARE submitted: submit only the missing ones."; exit 1; }
       JOBID=$(echo "$JOBID" | tail -n 1)   # last line only: qsub of Athene also prints a message
       echo "$JOBID  $script"
       sleep 3; fi                     # rule of Athene: wait between qsubs
}

# sim <simulation script> <cores> <MB per process> <walltime>: submits it if selected
sim() {
  case "$SELECTED" in *" $1 "*|*" all "*) ;; *) return ;; esac
  job "code_simulations/$1.R" "$2" "$3" "$4"
  SIM_JOBS=$SIM_JOBS:$JOBID
}

case "$SELECTED" in *" pilot "*) 
  # queue for short jobs (at most 1 hour), starts earlier than hartig
  QUEUE=express job hpc/pilot.R 16 $MB_LARGE 01:00:00 ;; esac

# Scripts with little work per runBenchmarks() call use fewer cores: with many cores,
# most of the time would be the start of the R workers (Athene asks for 95 % CPU use).

#   script                            cores  MB/proc.  walltime
sim 1_glm_pearsonChisq                4      $MB_LARGE  72:00:00
sim 2_glm_type1                       $PPN   $MB_LARGE  72:00:00
QUEUE=serial sim 3_glm_power          $PPN   $MB_LARGE  60:00:00   # starts earlier there
sim 3a_glm_dispersionStats            $PPN   $MB_SMALL  48:00:00
sim 3b_glmBin_ntrials                 8      $MB_SMALL  48:00:00
sim 3c_glm_power_NB_betabin           $PPN   $MB_SMALL  48:00:00
sim 3d_glm_power_underdisp            $PPN   $MB_SMALL  48:00:00
sim 4_glmm_pearsonChisq               $PPN   $MB_SMALL  48:00:00
sim 6_alternative_DHARMa              8      $MB_SMALL  48:00:00
sim 7_alternative_DHARma_glmm_power   8      $MB_SMALL  48:00:00
sim 8_glmm_approxDFpearson            $PPN   600        48:00:00   # glmmrBase

# GLMM power: a job array, one job per scenario (combination of parameters), number in TASK
# arr <simulation script> <queue> <scenarios> <cores> <MB per process> <walltime>
arr() {
  case "$SELECTED" in *" $1 "*|*" all "*) ;; *) return ;; esac
  QUEUE=$2 job "code_simulations/$1.R" "$4" "$5" "$6" -t "${TASKS:-$3}"
  ARRAY_JOBS=$ARRAY_JOBS:$JOBID
}
#   script             queue   scenarios  cores  MB/proc.  walltime
arr 5_glmm_power_bin   hartig  1-60       8      $MB_SMALL 96:00:00
# longer jobs in serial must use full nodes with 24 cores
arr 5_glmm_power_pois  serial  1-55       24     $MB_SMALL 48:00:00

# results: start only when all simulations submitted above finished without error
case "$SELECTED" in *" results "*|*" all "*)
  DEPEND=""
  if [ -n "$SIM_JOBS" ]; then DEPEND="afterok$SIM_JOBS"; fi
  if [ -n "$ARRAY_JOBS" ]; then DEPEND="${DEPEND:+$DEPEND,}afterokarray$ARRAY_JOBS"; fi
  if [ -n "$DEPEND" ]; then job hpc/run_results.sh 1 $MB_RESULTS 24:00:00 -W "depend=$DEPEND"
  else job hpc/run_results.sh 1 $MB_RESULTS 24:00:00; fi ;;
esac
