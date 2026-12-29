# Running everything on Athene (PBS)

One job per simulation script, each on one node, with the R workers running in parallel inside the job. The jobs are independent, so PBS runs as many at the same time as there are free cores. A last job makes all results and figures when all simulations have finished.

| File | What it does |
|---|---|
| `submit.sh` | submits the jobs; **cores, memory and time of every script are set here** |
| `run_script.pbs` | the PBS job, the same for all scripts |
| `pilot.R` | test job: runs `check_setup.R` and measures memory and time of the most expensive simulations |
| `check_setup.R` | tests packages, DHARMa version, pandoc and a small parallel run |
| `check_results.R` | shows which simulations are complete and their DHARMa version |
| `run_results.sh` | runs all scripts of `code_results` in the right order |
| `logs/` | output of R (`<script>.Rout`) and of PBS (`<job name>.pbs.log`) |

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

All simulation jobs together ask for 347 cores and 258 GB, more than the queue has. This is not a problem: submit `all`, and the jobs that do not fit wait until others finish. They would fill the whole queue. The nodes are shared with the queues `serial` and `common`, so jobs may also wait for jobs of other groups: `pbstop` shows all jobs on the nodes (`qstat` shows only your own). To use less, submit a few scripts at a time instead of `all`, and `results` at the end.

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
bash hpc/submit.sh 5_glmm_power_bin_10
bash hpc/submit.sh results         # when all simulations are complete
```

A script always starts from the beginning. With the same seed it gives the same results again.

## 4. Finish

`hpc/logs/run_results.sh.Rout` ends with "All results and figures were updated." The new files are in `data/`, `figures/` and `code_results/` (`.html`). Check them with `git status`, commit and push.

## Resources: where the numbers come from

Queue `hartig` (`qparams`): at most 672 h per job, and 144 jobs per user in the queue.

**Memory.** Each worker is a separate R process, so memory = (cores + 1) x memory per process; `submit.sh` calculates it. One worker used at most 1.1 GB with n = 10000 (`MB_LARGE`) and 0.5 GB in the other scripts (`MB_SMALL`), measured on a Mac with DHARMa 0.6.0. The pilot job measures it on Athene.

**Cores.** Each `runBenchmarks()` call starts new R workers, which takes some seconds (3 s with 4 cores on a Mac). This time is lost, so scripts with many short calls (`1`, `3b`, `6`, `7`) get fewer cores.

**Time.** Estimated from the times saved in the previous results and from one replicate measured with DHARMa 0.6.0 on a Mac (about 22 s for a GLMM with n = 1000, almost all in the refit):

| Scripts | Core hours (approx.) | Hours with 24 cores |
|---|---|---|
| `5_glmm_power_*` | 550 - 850 each, 4000 in total | 23 - 35 |
| `3_glm_power` | 270 | 11 |
| `2_glm_type1` | 190 | 8 |
| `3c`, `3d`, `8` | 30 - 80 each | 1 - 4 |
| others | less than 30 each | few |

The cores of Athene may be slower, so the walltimes in `submit.sh` are several times longer.
