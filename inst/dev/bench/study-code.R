# Stan code, data and one start of a model of a line list, from the package in
# `lib` with its own default curve. Arguments: lib, setting, model, output.
a <- commandArgs(TRUE)
library(epidisttree, lib.loc = if (nzchar(a[1])) a[1])
source("inst/dev/chronofix-comparison/design.R")
suppressPackageStartupMessages({library(epidist); library(brms)})
run <- filter(runs, setting == a[2], size == 300, rep == 1); fam0 <- stats::Gamma(link = "log"); set.seed(1)
make <- list(latent = as_epidist_tree_latent_model, marginal = as_epidist_tree_model)[[a[3]]]
arg <- list(readRDS(paste0("list-", a[2], ".rds")), study_delays(), obs_date = setting_obs_date(run$setting), date_min = design$start, id = "id")
d <- do.call(make, arg[names(arg) %in% c("", "id", "obs_date", names(formals(as_epidist_tree_model)))])
bfm <- bf(mu ~ 1); fam <- epidist_family(d, family = fam0); fo <- epidist_formula(d, fam, bfm)
rows <- epidist_transform_data_model(d, fam, fo)
sdata <- unclass(epidist(d, formula = bfm, family = fam0, fn = make_standata))
init <- epidist_fit_args(rows, list(backend = "cmdstanr", chains = 1), fam, fo)$init[1]
saveRDS(list(code = as.character(epidist(d, formula = bfm, family = fam0, fn = make_stancode)), data = sdata, init = init), a[4])
cat("BUILT", a, "days", sdata$edt_W, "\n")
