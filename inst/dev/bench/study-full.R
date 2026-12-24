# One full latent fit, with its chains side by side. The chain files, with
# warm-up, go to `study-out/csv` as the fit runs, and `study-chains.R` reads
# them, whether or not the fit ended.
source("inst/dev/chronofix-comparison/design.R")
suppressPackageStartupMessages({library(epidisttree); library(epidist); library(brms)})
a <- commandArgs(TRUE); run <- filter(runs, setting == a[1], size == 300, rep == as.integer(a[2]))
# `none` is a flat onset prior, and `true` the curve the finished lists are
# simulated from, both with nothing about the curve to estimate.
day <- seq_len(200)
prior <- switch(a[3],
  none = list(primary = "uniform"),
  true = list(root_curve = data.frame(date = design$start + day - 1, incidence = exp(-design$growth * abs(day - design$peak_day)))),
  list()
)
d <- do.call(as_epidist_tree_latent_model, c(list(simulate_run(run)$observed, study_delays(), obs_date = setting_obs_date(run$setting), date_min = design$start, id = "id"), prior))
dir.create("study-out/csv", FALSE, TRUE)
curve <- list(none = NULL, true = NULL, s = lroot ~ s(root_day, k = 4), poly = lroot ~ poly(root_day, 3))[[a[3]]]
f <- epidist(d, formula = if (is.null(curve)) bf(mu ~ 1) else bf(mu ~ 1, curve), family = stats::Gamma(link = "log"), backend = "cmdstanr", chains = 4, cores = 4, iter = 2000, seed = run$seed, refresh = 50, silent = 1, save_warmup = TRUE, output_dir = "study-out/csv")
cat("FIT ENDED\n")
