# epidisttree and chronofix on simulated data

This study fits `epidisttree` and `chronofix` to many simulated line lists and measures how well each recovers the truth.
It runs more replicates than the articles can afford.
It is not part of the package build (`^inst/dev$` is in `.Rbuildignore`).

## What it measures

Each line list has one group, four events and three gamma delays.
They are onset to report (mean 4, sd 2), onset to hospitalisation (mean 6, sd 3) and hospitalisation to death (mean 10, sd 5).
Onsets are uniform over 90 days.
Each date is missing with probability 0.2 and, if recorded, wrong with probability 0.05.
Every event has happened when the list is extracted, so neither tool needs right censoring.
`design.R` holds every setting, and it was fixed before any fit was run.

There are 30 replicates at each of 100, 300 and 1000 people (before missing dates), for each tool.
Both tools see the same line list in a replicate.

For each tool, size and parameter the study reports:

- Bias, the mean over replicates of the posterior median minus the truth.
- Coverage of the central 90% interval, with its Monte Carlo standard error.
- The minimum bulk effective sample size over the reported parameters, divided by the time of the fit.

The parameters are the mean and standard deviation of each delay, and `perror`.
`pmiss` is not compared.
`chronofix` has no parameter for it, and `epidisttree` drops it from the model when nothing is censored.
The mean is the main measure.
The standard deviation and `perror` are secondary.

The settings of each tool are:

- `epidisttree`: its defaults (`mu ~ 1` for a gamma family, the default priors, a curve for the onset dates, the default `max_delay`, `obs_date = Inf`) with the `epidist` and `brms` sampler defaults of 4 chains and 2000 iterations each.
- `latent`: `as_epidist_tree_latent_model()`, which samples a time for every event, with the same priors, chains and iterations.
  Its default metric is diagonal.
- `chronofix`: the settings of the Ebola article and chronofix-analysis, which are looser priors on the delays than the package defaults.
  It runs 2 chains of 6000 steps, with 2000 of burn-in and a thinning factor of 8.
  The package default is one chain of 1000 steps with no burn-in, which is too short to compare.

Every fit uses one core, with its chains one after another.
The time of a fit is the time spent sampling.
For `epidisttree` and `latent` it is the sum of the warm-up and sampling time of its chains.
It leaves out the one Stan compile per run.
For `chronofix` it is the time of `chronofix_mcmc()`.

## Files

- `design.R` holds the design and the simulator call.
- `fit.R` fits both tools to every replicate and saves one small summary per fit.
- `summarise.R` reads the summaries and writes `summary.csv`, `ess-per-second.csv`, `fits.csv` and `summary.png`.
- `slurm/` holds the scripts for the LSHTM HPC.

`fit.R` compiles the Stan model once and runs the fits in parallel with `parallel::mclapply()`.
The forked fits share the compiled model, because brms names a Stan file by a hash of its code.
A fit already saved is skipped, so an interrupted run resumes.
Results go to `results/` here, or to `CC_OUT`.

## Run it locally

Install `epidisttree`, `epidist`, `chronofix` and CmdStan.
Then shrink the run with the `CC_*` variables in `design.R`.

```sh
CC_SIZES=100 CC_REPS=2 CC_EDT_ITER=400 CC_EDT_CHAINS=2 \
  CC_CF_STEPS=800 CC_CF_BURNIN=200 CC_CORES=4 Rscript fit.R
Rscript summarise.R
```

A shrunk run only tests that the pipeline works.
Do not read its results.

## Run it on a Slurm cluster

The compute nodes may have no internet, so the sources are fetched on the login node.
The scripts were written for the LSHTM HPC, whose partition is `normal` and whose R module is `R/4.4.0`.
Their paths and module come from environment variables, which `slurm/submit.sh` sets.

1. On the login node, load R and run `Rscript slurm/prepare-chronofix.R LIB REPO`.
   It collects `chronofix` at the commit the articles use, and the packages it needs that `LIB` lacks, into a package repository in `REPO`.
2. Put the clone that holds this folder on the commit to run.
3. Run `slurm/submit.sh install`.
   It installs those packages and `epidisttree` into `LIB`.
4. Run `slurm/submit.sh n100`, `slurm/submit.sh n300` and `slurm/submit.sh n1000`.
   There is one job per size, and each runs its fits in parallel on its own cores, one per fit.
5. Once the jobs end, run `CC_OUT=RESULTS Rscript summarise.R` on the login node.
   It only reads the saved summaries.

For example:

```sh
export CC_LIB=$HOME/R/chronofix-study CC_REPO=$HOME/chronofix-repo
module load R/4.4.0
Rscript slurm/prepare-chronofix.R "$CC_LIB" "$CC_REPO"
slurm/submit.sh install
slurm/submit.sh n1000 --time=12:00:00   # an sbatch option overrides the default
```

`submit.sh` reads these variables, and each has a default.

| Variable | Meaning | Default |
|---|---|---|
| `CC_R_MODULE` | Module that provides R, empty for none | `R/4.4.0` |
| `CC_LIB` | R library to install into and use | `$HOME/R/chronofix-study` |
| `CC_EXTRA_LIB` | Second library, read after `CC_LIB`, for `epidisttree`'s dependencies | `$HOME/R/4.4` |
| `CC_REPO` | Package repository from `prepare-chronofix.R` | `$HOME/chronofix-repo` |
| `CC_CMDSTAN` | CmdStan folder | newest of `$HOME/.cmdstan/cmdstan-*` |
| `CC_PKG` | Clone of `epidisttree` to install | the clone that holds the script |
| `CC_OUT` | Results folder | `$HOME/chronofix-comparison/results` |
| `CC_LOGS` | Log folder | `$HOME/chronofix-comparison/logs` |

The December 2026 run took `epidist` 1.0.0.1000, `primarycensored` 1.6.0.1000, `brms` 2.24.1, `rstan` 2.39.1 and `StanHeaders` 2.39.2 from `CC_EXTRA_LIB` (`~/R/4.4`), not from the pinned repository.
It used `chronofix` 0.1.0 at the commit in `prepare-chronofix.R` and `monty` 0.4.15.
The branch `feat/chronofix-rerun-selfcontained` has a `prepare-chronofix.R` that pins `epidist` and `primarycensored` and builds every dependency into `CC_LIB`.

Partition, CPUs, memory and time are defaults in the sbatch files.
Logs are `CC_LOGS/<job>_<id>.out`.
`--test-only` after the job name checks a job without submitting it.
If a job hits its time limit, submit it again.
It resumes from the fits already saved.

`CC_TOOLS` picks the models to fit, such as `CC_TOOLS=latent`.
The latent fits take hours each at 300 people, so give them more cores and time.
The study has no latent fits at 1000 people.
