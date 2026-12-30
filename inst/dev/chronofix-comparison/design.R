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
  # How onsets and the extraction date are set.
  # - `flat`: onsets are uniform over `days`, and the line list is extracted
  #   once every event has happened. The assumptions of chronofix hold.
  # - `finished`: onsets grow at `growth` a day up to `peak_day` and then fall
  #   at the same rate, over the same `days`. The line list is extracted once
  #   every event has happened, so only the flat onsets of chronofix are wrong.
  # - `growing`: the same outbreak, extracted on `cut_day`, before the peak.
  #   Recent events have not happened yet. chronofix has no term for that.
  # The peak is sharp, so that neither a flat prior nor epidisttree's smooth
  # curve is the true shape in `finished`.
  growth = 0.1,
  peak_day = 45,
  cut_day = 40,
  # The start of the seeds.
  seed = 20261217,
  # One group with three delays, as in the Ebola article's gamma delays.
  # Onset to report, onset to hospitalisation, hospitalisation to death.
  events = c("onset", "report", "hosp", "death"),
  true_delays = tibble(
    delay = c("report", "hosp", "death"),
    mean = c(4, 6, 10), sd = c(2, 3, 5)
  ),
  # Onsets fall in 90 days, and each date is missing with probability `pmiss`
  # and otherwise wrong with probability `perror`.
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
  # Days after the latest recorded date that chronofix lets a date take in
  # the `growing` setting (see `chronofix_date_range()`).
  cf_buffer = 15,
  # Draws of the parameters for which epidisttree draws the true dates.
  onset_draws = env_num("CC_ONSET_DRAWS", 1000),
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
# seed. The sizes share their seeds, and each setting has its own. The size of
# a `flat` line list is the people simulated, where about 1 in 600 has no
# recorded date and is left out. In the others it is the people in the list.
runs <- bind_rows(
  expand_grid(setting = "flat", size = c(100, 300, 1000), rep = 1:30),
  expand_grid(setting = c("finished", "growing"), size = 300, rep = 1:30)
) |>
  mutate(
    row = row_number(),
    seed = design$seed + 10000 + rep +
      1e6 * (match(setting, c("flat", "finished", "growing")) - 1)
  )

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

# The line lists of each size in a setting that the study fits a tool to.
study_reps <- function(tool, setting) {
  return(if_else(tool == "latent" & setting != "flat", 5L, max(runs$rep)))
}

# Whether a task that fits the latent model also fits epidisttree's default
# model just before and just after it, only to time them on one core. The
# latent model otherwise runs in its own array, on another node or at another
# time, and how busy a node is changes the time of a fit.
time_default <- identical(Sys.getenv("CC_TIME_DEFAULT"), "yes")

# The date a line list is extracted, `Inf` once every event has happened.
setting_obs_date <- function(setting) {
  return(if (setting == "growing") design$start + design$cut_day - 1 else Inf)
}

# The range of dates chronofix allows, as arguments of its control function.
# The first day is the true one, as for epidisttree. The last is the latest
# recorded date once every event has happened, also as for epidisttree. In the
# `growing` setting it is `cf_buffer` days later, as chronofix has no
# censoring and needs room for the events that have not happened. Its
# `date_buffer` only sets an end that is not given.
chronofix_date_range <- function(observed, setting) {
  recorded <- as.Date(unlist(lapply(observed[design$events], as.character)))
  latest <- if (setting != "growing") {
    as.character(max(recorded, na.rm = TRUE))
  }
  return(list(
    earliest_possible_date = as.character(design$start),
    latest_possible_date = latest, date_buffer = design$cf_buffer
  ))
}

# `n` people of the study's delays, with onsets from `start` to `end` that grow
# at `growth` a day.
simulate_people <- function(n, start, end, growth, obs_date) {
  return(epidisttree::simulate_epidisttree(
    n, study_delays(),
    mean = design$true_delays$mean, sd = design$true_delays$sd,
    family = stats::Gamma(link = "log"),
    start = start, end = end, pgrowth = growth,
    pmiss = design$pmiss, perror = design$perror,
    obs_date = obs_date, date_min = design$start,
    max_delay = design$max_delay
  ))
}

# The outbreak that grows and then falls, once every event has happened. The
# two phases are simulated apart, as one simulation has one growth rate. The
# first pass finds the last true date, and the second lets wrong dates fall up
# to it in both phases.
simulate_finished <- function(n, seed) {
  peak <- design$start + design$peak_day - 1
  day <- seq_len(design$days)
  weight <- exp(-design$growth * abs(day - design$peak_day))
  set.seed(seed)
  n_up <- rbinom(1, n, sum(weight[day <= design$peak_day]) / sum(weight))
  phases <- function(obs_date) {
    set.seed(seed + 1e8)
    up <- simulate_people(
      n_up, design$start, peak, design$growth, obs_date
    )
    set.seed(seed + 2e8)
    down <- simulate_people(
      n - n_up, peak + 1, design$end, -design$growth, obs_date
    )
    return(map2(up, down, bind_rows))
  }
  last <- max(do.call(c, phases(NULL)$true[design$events]))
  return(phases(last))
}

# The simulated line list of one row of `runs`, as a list of the `observed` and
# `true` dates with one row per person and the same `id` in both.
simulate_run <- function(run) {
  size <- run$size
  seed <- run$seed
  setting <- run$setting
  if (setting == "flat") {
    set.seed(seed)
    sim <- simulate_people(size, design$start, design$end, 0, NULL)
    keep <- seq_len(nrow(sim$observed))
  } else {
    # More people than needed, as those with no recorded date are not in the
    # line list, and then the first `size` of them.
    n <- 3 * size
    sim <- if (setting == "finished") {
      simulate_finished(n, seed)
    } else {
      set.seed(seed)
      cut <- setting_obs_date(setting)
      simulate_people(n, design$start, cut, design$growth, cut)
    }
    set.seed(seed)
    keep <- sample.int(nrow(sim$observed), size)
  }
  return(map(
    sim[c("observed", "true")],
    \(x) mutate(x[keep, ], id = row_number())
  ))
}

# The name of the saved fit of a tool to each row of `runs`, without the file
# extension.
fit_name <- function(tool, runs) {
  return(sprintf(
    "%s-%s-%d-%02d", tool, runs$setting, runs$size, runs$rep
  ))
}
