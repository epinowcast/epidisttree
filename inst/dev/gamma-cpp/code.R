# Stan code, data and one start of the latent model of a line list of 300
# people from the comparison study. Arguments: family, setting, output,
# and `marginal` for the marginal model of the same line list.
a <- commandArgs(TRUE)
if (nzchar(Sys.getenv("LOAD_ALL"))) devtools::load_all(quiet = TRUE) else library(epidisttree)
source("inst/dev/chronofix-comparison/design.R")
suppressPackageStartupMessages({library(epidist); library(brms)})
run <- filter(runs, setting == a[2], size == 300, rep == 1)
ll <- simulate_run(run)$observed
fam0 <- if (a[1] == "gamma") stats::Gamma(link = "log") else epidist::gengamma()
set.seed(1)
marginal <- isTRUE(a[4] == "marginal")
arg <- list(ll, study_delays(), obs_date = setting_obs_date(run$setting), date_min = design$start, id = "id")
d <- do.call(if (marginal) as_epidist_tree_model else as_epidist_tree_latent_model, arg)
fam <- epidist_family(d, family = fam0); fo <- epidist_formula(d, fam, bf(mu ~ 1))
rows <- epidist_transform_data_model(d, fam, fo)
init <- epidist_fit_args(rows, list(backend = "cmdstanr", chains = 1), fam, fo)$init[[1]]
code <- as.character(epidist(d, formula = bf(mu ~ 1), family = fam0, fn = make_stancode))
saveRDS(list(code = code, data = unclass(epidist(d, formula = bf(mu ~ 1), family = fam0, fn = make_standata)), init = init), a[3])
cat("BUILT", a, "\n"); print(fam$link); print(unlist(init[lengths(init) < 5]))
