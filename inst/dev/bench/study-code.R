# Stan code, data and one start of a model of a line list, from the package in
# `lib` with its own default curve. Arguments: lib, setting, model, output, and
# `group` for a two-group covariate on the mean of every delay.
a <- commandArgs(TRUE)
library(epidisttree, lib.loc = if (nzchar(a[1])) a[1])
source("inst/dev/chronofix-comparison/design.R")
suppressPackageStartupMessages({library(epidist); library(brms)})
run <- filter(runs, setting == a[2], size == 300, rep == 1); fam0 <- stats::Gamma(link = "log"); set.seed(1)
make <- list(latent = as_epidist_tree_latent_model, marginal = as_epidist_tree_model)[[a[3]]]
ll <- readRDS(paste0("list-", a[2], ".rds")); ll$group <- c("a", "b")[1 + (seq_len(nrow(ll)) * 7) %% 5 %/% 3]
cov <- isTRUE(a[5] == "group")
arg <- list(ll, study_delays(), obs_date = setting_obs_date(run$setting), date_min = design$start, id = "id")
d <- do.call(make, arg[names(arg) %in% c("", "id", "obs_date", names(formals(as_epidist_tree_model)))])
fam <- epidist_family(d, family = fam0)
mus <- grep("^mu", fam$dpars, value = TRUE); cat("MEANS", mus, "\n")
bfm <- if (cov) do.call(bf, lapply(mus, function(m) as.formula(paste(m, "~ 1 + group")))) else bf(mu ~ 1)
fo <- epidist_formula(d, fam, bfm)
rows <- epidist_transform_data_model(d, fam, fo)
sdata <- unclass(epidist(d, formula = bfm, family = fam0, fn = make_standata))
init <- epidist_fit_args(rows, list(backend = "cmdstanr", chains = 1), fam, fo)$init[1]
saveRDS(list(code = as.character(epidist(d, formula = bfm, family = fam0, fn = make_stancode)), data = sdata, init = init), a[4])
cat("BUILT", a, "days", sdata$edt_W, "\n")
