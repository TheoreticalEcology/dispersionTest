# Running everything on Athene (PBS)

One job per simulation script, except `5_glmm_power_bin` and `5_glmm_power_pois`: these are job arrays, with one job per scenario (parameter combination: 60 binomial, 55 Poisson). Each job runs on one node, with the R workers running in parallel inside the job. The jobs are independent, so PBS runs as many at the same time as there are free cores. A last job makes all results and figures when all simulations have finished.

| File | What it does |
|---|---|
| `submit.sh` | submits the jobs; **cores, memory and time of every script are set here** |
| `run_script.pbs` | the PBS job, the same for all scripts |
| `pilot.R` | test job: runs `check_setup.R` and measures memory and time of the most expensive simulations |
| `check_setup.R` | tests packages, DHARMa version, pandoc and a small parallel run |
| `combine_5_glmm_power.R` | joins the scenarios of `5_glmm_power_*`, saved in `data/5_glmm_power/`, in the files used by `code_results` |
| `check_results.R` | shows which simulations are complete and their DHARMa version |
| `run_results.sh` | runs all scripts of `code_results` in the right order |
| `logs/` | output of R (`<script>.Rout`, `<script>.<scenario>.Rout` in the job arrays) and of PBS (`<job name>.pbs.log`) |

## Rules of Athene (login message)

| Rule | Here |
|---|---|
| jobs use at least 95 % of the CPU | scripts with short `runBenchmarks()` calls get only 4 - 8 cores |
| jobs use at least 80 % of the memory | `MB_LARGE` and `MB_SMALL` in `submit.sh`, to be set with the pilot job |
| jobs run at least 15 minutes | the test job is a pilot with real simulations |
| wait some seconds between `qsub`s | `submit.sh` waits 3 s after each job. The same for `qstat`: do not call it in a loop |
| nothing else than editing, compiling and submitting on `athene1` | never run simulations or results there. `check_results.R` only reads the data files (about a minute) |
| no parallel jobs with a lot of reading and writing | a script writes one file, only after each parameter combination |

Jobs that use less than requested reduce the number of jobs we can run later.

## 1. Prepare (only once)

On the login node, clone the repository. All commands below are run from its root:

```bash
git clone https://github.com/TheoreticalEcology/dispersionTest.git
cd dispersionTest
git checkout restructure-hpc
```

Create a conda environment with the R and package versions used in this repository. A new environment does not change others you use, e.g. `r_env`. The results `6`, `7` and `8` (`.Rmd`) also need pandoc:

```bash
conda create -n dispersionTest --override-channels -c conda-forge r-base=4.6.2 r-lme4=2.1_0 r-matrix=1.7_6 r-mass r-tidyverse=2.0.0 r-here r-ggbeeswarm r-cowplot r-patchwork=1.3.2 r-rmarkdown r-rmdformats pandoc r-remotes r-lmtest r-ape r-qgam r-sfsmisc r-r6 r-rcpp r-rcppeigen r-bh r-rcppparallel make sysroot_linux-64=2.17
conda activate dispersionTest     # after login, (base) is active
```

`sysroot_linux-64=2.17` is needed because Athene has an old system library (glibc 2.24): packages compiled for a newer one may not load.

DHARMa (the commit used here) and glmmrBase are not in conda-forge. In R:

```r
remotes::install_github("florianhartig/DHARMa/DHARMa", ref = "c25c5ad", upgrade = "never")
remotes::install_version("glmmrBase", "1.4.3", upgrade = "never", repos = "https://cloud.r-project.org")
```

If you have a file `~/.R/Makevars` made for another environment, write `R_MAKEVARS_USER=/dev/null R` instead of `R`, so that the packages are compiled with the compiler of this environment.

Check the nodes of the queue, their cores, and what is free now:

```bash
athinv hartig
liar
```

(if the output is not clear: `athinv --help`, or `np` in `pbsnodes -a`)

In December 2026, `hartig` had 11 nodes with 24 cores and 126 GB each (264 cores). `PPN` in `submit.sh` (cores per job, now 24) must not be larger than the cores of one node: all workers of a job have to be on the same node, so more than one node per job does not help.

The jobs in `hartig` together ask for 652 cores, more than the queue has: 60 scenarios of `5_glmm_power_bin` with 8 cores (480 cores) and the other scripts (172 cores). `3_glm_power` and the 55 scenarios of `5_glmm_power_pois` go to the public queue `serial` (at most 168 h per job), which also has other nodes. There, longer jobs must use full nodes, so each of these jobs gets 24 cores. This is not a problem: submit `all`, and the jobs that do not fit wait until others finish. They would fill the whole queue. The nodes are shared with the queues `serial` and `common`, so jobs may also wait for jobs of other groups: `pbstop` shows all jobs on the nodes (`qstat` shows only your own). To use less, submit a few scripts at a time instead of `all`, and `results` at the end.

## 2. Submit

```bash
conda activate dispersionTest
bash hpc/submit.sh pilot           # wait for it and read hpc/logs/pilot.R.Rout
```

The pilot prints values for `MB_LARGE` and `MB_SMALL`: write them in `submit.sh`. The last lines show the used and the requested memory and time (PBS updates them with some delay). Then:

```bash
DRYRUN=1 bash hpc/submit.sh all    # shows the jobs without submitting
bash hpc/submit.sh all
```

Do not submit a script that is already running: both jobs would write the same file.

## 3. Follow

```bash
qstat                              # my jobs
qstat -t                           # the same, with each scenario of the job arrays
tail hpc/logs/3_glm_power.R.Rout   # output of one script
Rscript hpc/check_results.R        # parameter combinations finished so far
jobeff <job number>                # used vs. requested cores and memory
showstart                          # when waiting jobs will start
```

Look at `jobeff` of each job after the first hour.

If `jobeff` shows that a job uses much less memory than requested, change it in `submit.sh` for the next jobs, or with `qalter -l mem=12000mb <job number>`.

If a simulation fails, the results job does not start (delete it with `qdel` if it is still in the queue). Read the end of the `.Rout` file:

- error in R: correct it first. The seeds are fixed, so the same script would stop again at the same place;
- no error message (job stopped by PBS: memory, walltime or node): change the resources in `submit.sh` if necessary.

Then submit again only what is missing:

```bash
bash hpc/submit.sh 3_glm_power
TASKS=3,17 bash hpc/submit.sh 5_glmm_power_bin   # scenarios missing in check_results.R
bash hpc/submit.sh results                       # when all simulations are complete
```

A script always starts from the beginning, and with the same seed it gives the same results again. Exception: `5_glmm_power_*` skip the scenarios already in `data/5_glmm_power/`. To run them again (e.g. with another DHARMa version), delete the files first.

## 4. Finish

`hpc/logs/run_results.sh.Rout` ends with "All results and figures were updated." The new files are in `data/`, `figures/` and `code_results/` (`.html`). Check them with `git status`, commit and push.

## Resources: where the numbers come from

Queue `hartig` (`qparams`): at most 672 h per job, and 144 jobs per user in the queue.

**Memory.** Each worker is a separate R process, so memory = (cores + 1) x memory per process; `submit.sh` calculates it. Pilot job on Athene (December 2026): at most 670 MB per worker with n = 10000 (`MB_LARGE`) and 320 MB in the GLMMs with n = 1000 (`MB_SMALL`). Script 8 uses about 1.5 times more than the other GLMMs (measured on a Mac).

**Cores.** Each `runBenchmarks()` call starts new R workers, which takes some seconds (3 s with 4 cores on a Mac). This time is lost, so scripts with many short calls (`1`, `3b`, `6`, `7`) get fewer cores.

**Time.** Estimated from the times saved in the previous results, and corrected with the pilot job: Athene (a node with 16 cores) needed 82 s for a GLMM with n = 1000 and 16 s for a GLM with n = 10000, 3.7 and 2.6 times more than a Mac.

| Scripts | Core hours (approx.) | Hours per job |
|---|---|---|
| `5_glmm_power_*` | 60 - 250 per scenario, 17000 in total | 8 - 33 (8 cores, binomial), 3 - 11 (24 cores, Poisson) |
| `3_glm_power` | 700 | 30 (24 cores) |
| `2_glm_type1` | 500 | 20 (24 cores) |
| `3c`, `3d`, `8` | 100 - 300 each | 5 - 12 (24 cores) |
| others | less than 110 each | few, up to 14 with 8 cores |

**Runtime of the tests.** `3_glm_power` and `5_glmm_power_*` also measure the runtime of each test. They are separate jobs, so the runtimes of different scripts are only comparable if the nodes have the same CPU: the CPU and the number of cores are saved with the results (`run.info`), and `code_results/5_runtime_results.R` warns if they differ.

The walltimes in `submit.sh` are at least 2 times longer than these estimates, because a job stopped by its walltime has to start again from the beginning.
