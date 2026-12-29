# Running everything on Athene (PBS)

One job per simulation script, each on one node, with the R workers running in parallel inside the job. The jobs are independent, so PBS runs as many at the same time as there are free cores. A last job makes all results and figures when all simulations have finished.

| File | What it does |
|---|---|
| `submit.sh` | submits the jobs; **cores, memory and time of every script are set here** |
| `run_script.pbs` | the PBS job, the same for all scripts |
| `check_setup.R` | tests packages, DHARMa version, pandoc and a small parallel run |
| `check_results.R` | shows which simulations are complete and their DHARMa version |
| `run_results.sh` | runs all scripts of `code_results` in the right order |
| `logs/` | output of R (`<script>.Rout`) and of PBS (`<job name>.pbs.log`) |

## 1. Prepare (only once)

On the login node, clone the repository. All commands below are run from its root:

```bash
git clone https://github.com/TheoreticalEcology/dispersionTest.git
cd dispersionTest
git checkout restructure-hpc
```

Install the packages in the conda environment `r_env`. The results `6`, `7` and `8` (`.Rmd`) also need pandoc:

```bash
conda activate r_env
conda install -c conda-forge pandoc
R
```
```r
install.packages(c("remotes", "lme4", "tidyverse", "here", "glmmrBase", "ggbeeswarm",
                   "cowplot", "patchwork", "rmarkdown", "rmdformats"))
remotes::install_github("florianhartig/DHARMa/DHARMa", ref = "c25c5ad")
```

Check the cores of the nodes of the queue (`np`), and how many are in use (`jobs`):

```bash
qparams hartig
pbsnodes -a
```

`PPN` in `submit.sh` (cores per job, now 24) must not be larger than the cores (`np`) of one node. All workers of a job have to be on the same node, so more than one node per job does not help.

If all jobs run at the same time, they use 416 cores and 400 GB (17 jobs with 24 cores, one with 8). Ask the group how much of the queue you can use. To use less, submit a few scripts at a time instead of `all`, and `results` at the end.

## 2. Submit

```bash
conda activate r_env
bash hpc/submit.sh check_setup     # wait for it and read hpc/logs/check_setup.R.Rout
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
```

If `jobeff` shows that a job uses much less memory than requested, change it in `submit.sh` for the next jobs, or with `qalter -l mem=16gb <job number>`.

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

Queue `hartig` (`qparams`): at most 12 nodes, 1500 GB of memory and 672 h per job, and 144 jobs per user in the queue.

**Memory.** Each worker is a separate R process, so memory = (cores + 1) x memory per worker. One worker used at most 1.1 GB with n = 10000 (scripts 2 and 3) and 0.5 GB in the other scripts (measured on a Mac with DHARMa 0.6.0). In script 1 the workers also receive all previous simulations (160 MB at the end). If you change `PPN`, change the memory in proportion.

**Time.** Estimated from the times saved in the previous results and from one replicate measured with DHARMa 0.6.0 on a Mac (about 22 s for a GLMM with n = 1000, almost all in the refit):

| Scripts | Core hours (approx.) | Hours with 24 cores |
|---|---|---|
| `5_glmm_power_*` | 550 - 850 each, 4000 in total | 23 - 35 |
| `3_glm_power` | 270 | 11 |
| `2_glm_type1` | 190 | 8 |
| `3c`, `3d`, `8` | 30 - 80 each | 1 - 4 |
| others | less than 30 each | few |

The cores of Athene may be slower, so the walltimes in `submit.sh` are several times longer.
