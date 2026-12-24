# The marginal model on the same list and curve, to compare with the latent
# one. Arguments: setting, replicate, quadrature nodes, curve.
source("inst/dev/chronofix-comparison/design.R")
suppressPackageStartupMessages({library(epidisttree); library(epidist); library(brms)})
a <- commandArgs(TRUE); run <- filter(runs, setting == a[1], size == 300, rep == as.integer(a[2]))
d <- as_epidist_tree_model(simulate_run(run)$observed, study_delays(), obs_date = setting_obs_date(run$setting), date_min = design$start, id = "id", quad_nodes = as.integer(a[3]))
dir.create("study-out/csv", FALSE, TRUE)
f <- epidist(d, formula = if (a[4] == "default") bf(mu ~ 1) else bf(mu ~ 1, list(s = lroot ~ s(root_day, k = 4), poly = lroot ~ poly(root_day, 3))[[a[4]]]), family = stats::Gamma(link = "log"), backend = "cmdstanr", chains = 4, cores = 4, iter = 2000, seed = run$seed, refresh = 50, silent = 1, save_warmup = TRUE, output_dir = "study-out/csv")
cat("FIT ENDED\n")
