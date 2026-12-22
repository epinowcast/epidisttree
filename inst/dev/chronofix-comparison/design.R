# The fixed design of the epidisttree and chronofix comparison.
#
# Every script reads the design from here. It was set before any fit was run
# and is not changed after seeing results. The `CC_*` environment variables
# only shrink the run for smoke tests, and the summary records what was used.
library(dplyr)
library(purrr)
library(tidyr)

env_num <- function(name, default) {
  x <- Sys.getenv(name, unset = "")
  return(if (nzchar(x)) as.numeric(strsplit(x, ",")[[1]]) else default)
}

env_chr <- function(name, default) {
  x <- Sys.getenv(name, unset = "")
  return(if (nzchar(x)) strsplit(x, ",")[[1]] else default)
}

design <- list(
  # The start of the seeds.
  seed = 20261217,
  # One group with three delays, as in the Ebola article's gamma delays.
  # Onset to report, onset to hospitalisation, hospitalisation to death.
  events = c("onset", "report", "hosp", "death"),
  true_delays = tibble(
    delay = c("report", "hosp", "death"),
    mean = c(4, 6, 10), sd = c(2, 3, 5)
  ),
  # Onsets are uniform over 90 days, a line list is extracted once every
  # event has happened, and each recorded date is missing with probability
  # `pmiss` and otherwise wrong with probability `perror`.
  start = as.Date("2025-01-01"),
  days = 90,
  pmiss = 0.2,
  perror = 0.05,
  max_delay = 60,
  # epidisttree: the defaults of epidist and brms (4 chains, 1000 warm-up and
  # 1000 sampling iterations each), run one chain after another on one core.
  edt_chains = env_num("CC_EDT_CHAINS", 4),
  edt_iter = env_num("CC_EDT_ITER", 2000),
  # chronofix: the settings of the Ebola article, which are those of
  # chronofix-analysis, with 2 chains run one after another on one core.
  cf_chains = env_num("CC_CF_CHAINS", 2),
  cf_steps = env_num("CC_CF_STEPS", 6000),
  cf_burnin = env_num("CC_CF_BURNIN", 2000),
  cf_thin = env_num("CC_CF_THIN", 8),
  cf_buffer = 15,
  # Coverage is of the central 90% interval.
  interval = 0.9
)
design$end <- design$start + design$days - 1

# The delays of the model, one pathway.
study_delays <- function() {
  return(epidisttree::epidisttree_delays(
    c("onset", "onset", "hosp"), c("report", "hosp", "death"),
    name = design$true_delays$delay
  ))
}

# Every line list of the study, one per row. The row number is the task of the
# Slurm array, so new rows go at the end. A line list and its fits share one
# seed, and the sizes share their seeds. The size is the people simulated,
# before those with no recorded date are left out.
runs <- expand_grid(
  setting = "flat", size = c(100, 300, 1000), rep = 1:30
) |>
  mutate(row = row_number(), seed = design$seed + 10000 + rep)

# The rows picked by `CC_SETTINGS`, `CC_SIZES` and `CC_REPS` (the first so
# many replicates), each every row by default.
selected_runs <- function() {
  return(filter(
    runs,
    setting %in% env_chr("CC_SETTINGS", unique(runs$setting)),
    size %in% env_num("CC_SIZES", unique(runs$size)),
    rep <= env_num("CC_REPS", max(runs$rep))
  ))
}

# The tools to fit. `latent` is epidisttree's latent model, which takes hours
# at 300 people, so it is only fitted when `CC_TOOLS` names it.
tools <- env_chr("CC_TOOLS", c("epidisttree", "chronofix"))

# The simulated line list of one row of `runs`, as a data frame of dates.
simulate_run <- function(run) {
  set.seed(run$seed)
  sim <- epidisttree::simulate_epidisttree(
    run$size, study_delays(),
    mean = design$true_delays$mean, sd = design$true_delays$sd,
    family = stats::Gamma(link = "log"),
    start = design$start, end = design$end,
    pmiss = design$pmiss, perror = design$perror,
    max_delay = design$max_delay
  )
  return(mutate(sim$observed, id = row_number()))
}
