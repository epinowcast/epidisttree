# Summarises the fits saved by `fit.R`: bias and coverage of each parameter
# and the minimum effective sample size per second, by tool and size.
# Writes `summary.csv`, `ess-per-second.csv`, `fits.csv` (one row per fit and
# parameter), `onsets.csv`, `chains.csv` (one row per Stan chain) and
# `summary.pdf` to the results folder (`$CC_OUT`, default `results`).
#
# `paired-times.csv` compares the time and the effective sample size per second
# of two tools fitted to a line list in the same task, one after the other on
# one core. For the latent model, the default model's time is the mean of the
# fits just before and just after it (`CC_TIME_DEFAULT`).
#
# `missing.csv` names each fit that should be there and is not, with the
# number of its Stan chains that finished. `summary.csv` and
# `ess-per-second.csv` give the fits expected and the line lists missing from
# each row, and the figure names the missing fits. The script then ends with
# an error. The fits expected are those of the study (`study_reps()` in
# `design.R`), for the tools, settings and sizes picked by the `CC_*` variables
# and any other that has a saved fit. `CC_REPS` only applies to those picked.
#
# Bias is the mean over replicates of the posterior median minus the truth.
# Coverage is the share of replicates whose central 90% interval holds the
# truth, with its Monte Carlo standard error. The minimum effective sample
# size is the smallest bulk ESS of the reported parameters (the delay means
# and standard deviations and perror) divided by the time the fit took on
# one core, with its chains one after another.
args <- commandArgs(FALSE)
here <- dirname(sub("^--file=", "", args[grepl("^--file=", args)][1]))
library(dplyr)
library(purrr)
library(tidyr)
library(ggplot2)
source(file.path(here, "design.R"))

out_dir <- Sys.getenv("CC_OUT", unset = file.path(here, "results"))
fits <- list.files(file.path(out_dir, "fits"), "[.]rds$", full.names = TRUE) |>
  map(readRDS) |>
  bind_rows(tibble(
    tool = character(), setting = character(), size = numeric(),
    rep = integer(), process = character()
  ))

# The fits that should be there, and those that are not.
picked <- selected_runs() |>
  distinct(setting, size) |>
  cross_join(tibble(tool = tools)) |>
  mutate(reps = env_num("CC_REPS", NA))
expected <- distinct(fits, tool, setting, size) |>
  anti_join(picked, by = c("tool", "setting", "size")) |>
  bind_rows(picked) |>
  mutate(reps = coalesce(reps, study_reps(tool, setting))) |>
  inner_join(
    runs,
    by = c("setting", "size"), relationship = "many-to-many"
  ) |>
  filter(rep <= reps) |>
  select(-reps)
expected$name <- fit_name(expected$tool, expected)
# CmdStan writes the time a chain took once it has finished.
count_finished <- function(name) {
  csv <- list.files(file.path(out_dir, "csv", name), "[.]csv$",
    full.names = TRUE
  )
  return(sum(map_lgl(csv, \(x) any(grepl("Elapsed Time", readLines(x))))))
}
missing <- expected |>
  anti_join(fits, by = c("tool", "setting", "size", "rep")) |>
  mutate(chains_finished = map_int(name, count_finished)) |>
  select(name, tool, setting, size, rep, row, seed, chains_finished)
write.csv(missing, file.path(out_dir, "missing.csv"), row.names = FALSE)

# Names the missing fits in the log and ends with an error if there are any.
report_missing <- function() {
  if (nrow(missing) == 0) {
    cat("\nCOMPLETE: all", nrow(expected), "fits are there.\n")
    return(invisible())
  }
  cat(
    "\nINCOMPLETE:", nrow(missing), "of", nrow(expected),
    "fits missing. No table or figure includes them.\n"
  )
  cat(
    sprintf(
      "MISSING %s, %d chains finished\n",
      missing$name, missing$chains_finished
    ),
    sep = ""
  )
  quit(status = 1)
}
if (nrow(fits) == 0) report_missing()

fits <- fits |>
  mutate(
    covered = lower <= truth & truth <= upper,
    tool = factor(tool, c("epidisttree", "latent", "chronofix"))
  )

# Adds the number of fits expected and the line lists missing to a summary.
add_missing <- function(x) {
  counts <- expected |>
    mutate(gone = name %in% missing$name) |>
    group_by(tool, setting, size) |>
    summarise(
      expected = n(), missing = paste(rep[gone], collapse = " "),
      .groups = "drop"
    ) |>
    mutate(tool = factor(tool, levels(fits$tool)))
  return(x |>
    right_join(counts, by = c("tool", "setting", "size")) |>
    mutate(reps = coalesce(reps, 0L)) |>
    relocate(expected, missing, .after = reps))
}

write.csv(
  select(fits, -covered, -process),
  file.path(out_dir, "fits.csv"),
  row.names = FALSE
)

summary_by <- fits |>
  group_by(tool, setting, size, parameter) |>
  summarise(
    reps = n(),
    truth = first(truth),
    bias = mean(median - truth),
    relative_bias = bias / truth,
    coverage = mean(covered),
    coverage_se = sqrt(coverage * (1 - coverage) / reps),
    width = mean(upper - lower),
    max_rhat = max(rhat),
    .groups = "drop"
  ) |>
  add_missing()
write.csv(summary_by, file.path(out_dir, "summary.csv"), row.names = FALSE)

ess_by <- fits |>
  group_by(tool, setting, size, rep) |>
  summarise(
    min_ess = min(ess), seconds = first(seconds),
    divergences = first(divergences), .groups = "drop"
  ) |>
  mutate(min_ess_per_second = min_ess / seconds) |>
  group_by(tool, setting, size) |>
  summarise(
    reps = n(),
    median_seconds = median(seconds),
    median_min_ess = median(min_ess),
    median_min_ess_per_second = median(min_ess_per_second),
    total_divergences = sum(divergences),
    .groups = "drop"
  ) |>
  add_missing()
write.csv(ess_by, file.path(out_dir, "ess-per-second.csv"), row.names = FALSE)

# The imputed onsets of people with no recorded onset, in days from the true
# one. Each line list gives one value of each measure.
onset_files <- list.files(
  file.path(out_dir, "onsets"), "[.]rds$",
  full.names = TRUE
)
if (length(onset_files) > 0) {
  onsets <- onset_files |>
    map(readRDS) |>
    bind_rows() |>
    group_by(tool, setting, size, rep) |>
    summarise(
      people = n(),
      mean_error = mean(mean - truth),
      mean_absolute_error = mean(abs(median - truth)),
      coverage = mean(lower <= truth & truth <= upper),
      width = mean(upper - lower), .groups = "drop"
    )
  write.csv(onsets, file.path(out_dir, "onsets.csv"), row.names = FALSE)
}

# The times, step size and leapfrog steps of each Stan chain.
chain_files <- list.files(
  file.path(out_dir, "chains"), "[.]rds$",
  full.names = TRUE
)
if (length(chain_files) > 0) {
  chains <- bind_rows(map(chain_files, readRDS))
  write.csv(chains, file.path(out_dir, "chains.csv"), row.names = FALSE)
}

# Two tools in the same task, so on one core of one node.
speeds <- fits |>
  group_by(tool, setting, size, rep) |>
  summarise(
    process = first(process), seconds = first(seconds), min_ess = min(ess),
    .groups = "drop"
  )
default_speed <- speeds |>
  filter(tool == "epidisttree") |>
  select(
    setting, size, rep, process,
    default_seconds = seconds, default_min_ess = min_ess
  )
timing <- list.files(
  file.path(out_dir, "timing"), "[.]rds$",
  full.names = TRUE
) |>
  map(readRDS) |>
  bind_rows(tibble(
    when = character(), setting = character(), size = numeric(),
    rep = integer(), min_ess = numeric(), warmup_seconds = numeric(),
    sampling_seconds = numeric(), leapfrogs = numeric()
  )) |>
  group_by(setting, size, rep, when) |>
  summarise(
    seconds = sum(warmup_seconds + sampling_seconds),
    min_ess = first(min_ess), .groups = "drop"
  ) |>
  group_by(setting, size, rep) |>
  summarise(
    fits = n(), default_seconds = mean(seconds),
    default_min_ess = first(min_ess),
    after_over_before = seconds[match("after", when)] /
      seconds[match("before", when)],
    .groups = "drop"
  )
paired <- bind_rows(
  speeds |>
    filter(tool == "chronofix") |>
    inner_join(
      default_speed,
      by = c("setting", "size", "rep", "process"), na_matches = "never"
    ),
  speeds |>
    filter(tool == "latent") |>
    inner_join(filter(timing, fits == 2), by = c("setting", "size", "rep")) |>
    select(-fits)
) |>
  select(-process) |>
  mutate(
    time_ratio = seconds / default_seconds,
    ess_per_second_ratio = (min_ess / seconds) /
      (default_min_ess / default_seconds)
  )
write.csv(paired, file.path(out_dir, "paired-times.csv"), row.names = FALSE)
half <- filter(timing, fits < 2)
if (nrow(half) > 0) {
  cat(
    "TIMING of the default model is there on one side only for",
    paste(fit_name("latent", half), collapse = ", "), "\n"
  )
}

p <- summary_by |>
  filter(reps > 0) |>
  pivot_longer(
    c(relative_bias, coverage),
    names_to = "measure", values_to = "value"
  ) |>
  mutate(
    measure = if_else(measure == "coverage", "90% interval coverage",
      "Relative bias of the posterior median"
    )
  ) |>
  ggplot(aes(x = factor(size), y = value, colour = tool)) +
  geom_point(position = position_dodge(width = 0.5)) +
  facet_grid(vars(measure, setting), vars(parameter), scales = "free_y") +
  geom_hline(
    data = tibble(
      measure = c("90% interval coverage", "Relative bias of the posterior median"),
      y = c(0.9, 0)
    ),
    aes(yintercept = y), linetype = "dashed", inherit.aes = FALSE
  ) +
  labs(
    x = "Line list size", y = NULL, colour = NULL,
    subtitle = if (nrow(missing) > 0) {
      paste(strwrap(paste0(
        "INCOMPLETE, ", nrow(missing), " of ", nrow(expected),
        " fits missing: ", paste(missing$name, collapse = ", ")
      ), 180), collapse = "\n")
    }
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")
ggsave(file.path(out_dir, "summary.pdf"), p, width = 14, height = 5)

print(as.data.frame(ess_by), row.names = FALSE)
print(as.data.frame(summary_by), row.names = FALSE, digits = 2)
paired |>
  group_by(tool, setting, size) |>
  summarise(
    lists = n(), median_time_ratio = median(time_ratio),
    median_ess_per_second_ratio = median(ess_per_second_ratio),
    .groups = "drop"
  ) |>
  as.data.frame() |>
  print(row.names = FALSE, digits = 3)

report_missing()
