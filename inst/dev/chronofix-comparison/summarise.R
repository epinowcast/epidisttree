# Summarises the fits saved by `fit.R`: bias and coverage of each parameter
# and the minimum effective sample size per second, by tool and size.
# Writes `summary.csv`, `ess-per-second.csv`, `fits.csv` (one row per fit and
# parameter), `onsets.csv`, `chains.csv` (one row per Stan chain) and
# `summary.pdf` to the results folder (`$CC_OUT`, default `results`).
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

out_dir <- Sys.getenv("CC_OUT", unset = file.path(here, "results"))
fits <- list.files(file.path(out_dir, "fits"), "[.]rds$", full.names = TRUE) |>
  map(readRDS) |>
  bind_rows()
stopifnot(nrow(fits) > 0)
# Fits saved before the study had settings are of the flat one.
if (!"setting" %in% names(fits)) fits$setting <- "flat"
fits$setting <- coalesce(fits$setting, "flat")

fits <- fits |>
  mutate(
    covered = lower <= truth & truth <= upper,
    tool = factor(tool, c("epidisttree", "latent", "chronofix"))
  )

write.csv(
  select(fits, -covered),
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
  )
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
  )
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

p <- summary_by |>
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
  labs(x = "Line list size", y = NULL, colour = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")
ggsave(file.path(out_dir, "summary.pdf"), p, width = 14, height = 5)

print(as.data.frame(ess_by), row.names = FALSE)
print(as.data.frame(summary_by), row.names = FALSE, digits = 2)
