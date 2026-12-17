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

design <- list(
  # Line list sizes (people before missing dates and truncation), replicates
  # per size, and the shared start of the seeds.
  sizes = env_num("CC_SIZES", c(100, 300, 1000)),
  reps = env_num("CC_REPS", 30),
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
  # chronofix-analysis, with the chains run one after another on one core.
  cf_chains = env_num("CC_CF_CHAINS", 4),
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

# The seed of replicate `rep` at size `size`, shared by both tools.
rep_seed <- function(size, rep) {
  return(design$seed + 10000 * which(design$sizes == size) + rep)
}

# One simulated line list, as a data frame of character dates.
simulate_rep <- function(size, rep) {
  set.seed(rep_seed(size, rep))
  sim <- epidisttree::simulate_epidisttree(
    size, study_delays(),
    mean = design$true_delays$mean, sd = design$true_delays$sd,
    family = stats::Gamma(link = "log"),
    start = design$start, end = design$end,
    pmiss = design$pmiss, perror = design$perror,
    max_delay = design$max_delay
  )
  return(mutate(sim$observed, id = row_number()))
}
