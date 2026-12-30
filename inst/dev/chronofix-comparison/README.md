# epidisttree and chronofix on simulated data

This study fits `epidisttree` and `chronofix` to many simulated line lists and measures how well each recovers the truth.
It runs more replicates than the articles can afford.
It is not part of the package build (`^inst/dev$` is in `.Rbuildignore`).

## What it measures

Each line list has one group, four events and three gamma delays.
They are onset to report (mean 4, sd 2), onset to hospitalisation (mean 6, sd 3) and hospitalisation to death (mean 10, sd 5).
Each date is missing with probability 0.2 and, if recorded, wrong with probability 0.05.
There are three settings for the onsets and the date the list is extracted.

| Setting | Onsets | Extracted | What `chronofix` assumes |
|---|---|---|---|
| `flat` | Uniform over 90 days | Once every event has happened | Holds |
| `finished` | Grow at 0.1 a day to day 45, then fall at 0.1 a day to day 90 | Once every event has happened | Onsets are not flat |
| `growing` | The same outbreak | On day 40, before the peak | Onsets are not flat, and recent events have not happened yet |

`chronofix` has no right censoring or truncation, so `growing` is outside what it was built for.
The peak of `finished` is sharp, so the smooth curve of `epidisttree` is not the true shape either.
Each setting has its own seeds.
`growing` gives `epidisttree` the extraction date as `obs_date`.
The other two use `obs_date = Inf`.
Both packages are told the first day a date can take, the first day of the simulation.
The last day is the latest recorded date for both, except that `growing` leaves `chronofix` 15 days after it, as it has no censoring and needs room for events that have not happened.
`design.R` holds every setting, and it was fixed before any fit was run.

The `flat` setting has 30 replicates at each of 100, 300 and 1000 people (before missing dates), for each tool.
`finished` and `growing` have 30 replicates of 300 people in the line list.
Both tools see the same line list in a replicate.

For each tool, setting, size and parameter the study reports:

- Bias, the mean over replicates of the posterior median minus the truth.
- Coverage of the central 90% interval, with its Monte Carlo standard error.
- The minimum bulk effective sample size over the reported parameters, divided by the time of the fit.

For people with no recorded onset it also reports the imputed onsets against the true ones: the mean error, the mean absolute error and the coverage of the 90% interval, each for one line list.

The parameters are the mean and standard deviation of each delay, and `perror`.
`pmiss` is not compared.
`chronofix` has no parameter for it, and `epidisttree` drops it from the model when nothing is censored.
The mean is the main measure.
The standard deviation and `perror` are secondary.

The settings of each tool are:

- `epidisttree`: `mu ~ 1` for a gamma family and the default onset curve `lroot ~ s(root_day, k = 8, fx = TRUE)`, with the default priors and `max_delay`.
  It has the `epidist` and `brms` sampler defaults of 4 chains and 2000 iterations each.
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

- `design.R` holds the design, the table `runs` with one row per line list, and the simulator call.
- `fit.R` simulates a line list, fits every tool to it in turn on one core, and saves one small summary per fit, one of the imputed onsets, and the times, step size and leapfrog steps of each Stan chain.
  CmdStan writes the draws of each chain to `csv/` in the results folder as it runs, so finished chains are kept if the fit is stopped.
- `summarise.R` reads the summaries and writes `summary.csv`, `ess-per-second.csv`, `paired-times.csv`, `fits.csv`, `onsets.csv`, `chains.csv` and `summary.pdf`.
  How busy a node is changes the time of a fit, so compare times with `paired-times.csv`.
  Each of its rows compares two models fitted to one line list, one after the other on one core.
  Compare sizes by the time per leapfrog step in `chains.csv` as well.
  It names the fits that are missing in `missing.csv`, in the summary tables and on the figure, and then ends with an error.
- `slurm/` holds the scripts for a Slurm cluster.

A row of `runs` has the setting, size, replicate and seed of a line list, and its number is its task in the Slurm array.
A fit already saved is skipped, so an interrupted run resumes.
Results go to `results/` here, or to `CC_OUT`.

These variables pick what to run.

| Variable | Meaning | Default |
|---|---|---|
| `CC_SETTINGS` | Settings, comma separated | all |
| `CC_SIZES` | Sizes, comma separated | all |
| `CC_REPS` | The first so many line lists of each | all |
| `CC_TOOLS` | Tools to fit, comma separated, from `epidisttree`, `chronofix` and `latent` | `epidisttree,chronofix` |

With `CC_TIME_DEFAULT=yes`, a task that fits `latent` also fits the default model just before and just after it.
Those two fits are only for timing.
They go to `timing/` in the results folder, and no table of estimates uses them.

A `latent` fit takes hours at 300 people, and the study has none at 1000.
The study fits `latent` to every `flat` line list of 100 and 300 people, and to the first five of `finished` and of `growing`.

## Run it locally

Install `epidisttree`, `epidist`, `chronofix` and CmdStan.
Then shrink the run with the variables above and those in `design.R`.

```sh
CC_SIZES=100 CC_REPS=2 CC_EDT_ITER=400 CC_EDT_CHAINS=2 \
  CC_CF_STEPS=800 CC_CF_BURNIN=200 Rscript fit.R
Rscript summarise.R
```

A shrunk run only tests that the pipeline works.
Do not read its results.

## Run it on a Slurm cluster

Put the clone that holds this folder on the commit to run, and run these on the login node.

```sh
export CC_LIB=$HOME/R/chronofix-study CC_REPO=$HOME/chronofix-repo
module load R/4.4.0
Rscript slurm/prepare-chronofix.R "$CC_LIB" "$CC_REPO"
slurm/submit.sh
```

The compute nodes may have no internet, so `prepare-chronofix.R` fetches the sources first.
It collects `chronofix` at the commit the articles use, and the packages it needs that `CC_LIB` lacks.
It also collects `epidist` and `primarycensored` at the commits named at its top.
`submit.sh` then submits three jobs.
The fits start once the install has succeeded, and the summary starts once every fit has ended.

1. `install.sbatch` installs those packages and `epidisttree` into `CC_LIB`, copies CmdStan and compiles the Stan models once.
2. `fit.sbatch` is an array with one task per line list, each on one core.
   A task fits every tool to its line list, so their times are from the same node.
   At most 35 tasks run at once.
3. `summarise.sbatch` runs `summarise.R`.

These run the `latent` fits of the study, each once the jobs before it have ended.

```sh
CC_TOOLS=latent CC_SETTINGS=flat CC_SIZES=100,300 slurm/submit.sh
CC_TOOLS=latent CC_SETTINGS=finished,growing CC_REPS=5 slurm/submit.sh
```

If a task fails or reaches its time limit, the summary still runs, and its job fails so that the gap is seen.
Its log and `missing.csv` name each missing fit and how many of its chains finished.
That count covers every attempt at the fit, as a new attempt leaves the earlier chains in place.
Run `submit.sh` again, and the tasks whose fits are saved end at once.
Do not run it while an earlier array still runs, as it installs the package again, unless `CC_JOBS=fits` leaves the install out.

Several arrays can share one install.
Submit the install once with `CC_JOBS=install` and every setting, size and tool they need.
Then submit each array with `CC_JOBS=fits` and `CC_AFTER=afterok:` followed by the number of the install job.
`CC_MAX_TASKS` is for each array, so arrays that run at the same time have to share it out.

Options go to the array, such as `slurm/submit.sh --time=12:00:00`, and `--test-only` checks the jobs without submitting them.
The time limit is otherwise set by the largest size picked.
`--exclude` keeps every task on one type of node, which matters when times are compared between line lists.
The log of each task names its processor.

`submit.sh` also reads these variables.

| Variable | Meaning | Default |
|---|---|---|
| `CC_MAX_TASKS` | Tasks that run at once | `35` |
| `CC_JOBS` | `install` for the install alone, `fits` for the array and summary without it | `all` |
| `CC_AFTER` | Slurm dependency of the array with `CC_JOBS=fits` | none |
| `CC_R_MODULE` | Module that provides R, empty for none | `R/4.4.0` |
| `CC_LIB` | R library to install into and use | `$HOME/R/chronofix-study` |
| `CC_EXTRA_LIB` | Second library, read after `CC_LIB`, for `epidisttree`'s other dependencies | `$HOME/R/4.4` |
| `CC_REPO` | Package repository from `prepare-chronofix.R` | `$HOME/chronofix-repo` |
| `CC_CMDSTAN` | CmdStan to copy | newest of `$HOME/.cmdstan/cmdstan-*` |
| `CC_PKG` | Clone of `epidisttree` to install | the clone that holds the script |
| `CC_BUILD` | Folder for the copy of CmdStan and the compiled models | `$HOME/chronofix-comparison/build` |
| `CC_OUT` | Results folder | `$HOME/chronofix-comparison/results` |
| `CC_LOGS` | Log folder | `$HOME/chronofix-comparison/logs` |
| `SBATCH_PARTITION` | Partition of all three jobs | `normal` |

The [saved results](https://github.com/epinowcast/epidisttree/releases/tag/chronofix-study-202612-k4) are from the December 2026 run, with `epidisttree` at commit 515372b8.
Its onset curve had `k = 4`.
Its `metadata.json` gives the versions of the main packages.
That run took `epidist` 1.0.0.1000, `primarycensored` 1.6.0.1000, `brms` 2.24.1, `rstan` 2.39.1 and `StanHeaders` 2.39.2 from `CC_EXTRA_LIB` (`~/R/4.4`), not from the pinned repository.
It used `chronofix` 0.1.0 at the commit in `prepare-chronofix.R` and `monty` 0.4.15.
The branch `feat/chronofix-rerun-selfcontained` has a `prepare-chronofix.R` that pins `epidist` and `primarycensored` and builds every dependency into `CC_LIB`.
