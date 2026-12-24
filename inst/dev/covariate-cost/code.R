# Stan code, data and one start of the latent model of a line list of 300
# people from the comparison study, for each covariate on the mean of every
# delay. `prof` keeps the profile() statements, which count the stages.
# Argument: setting.
a <- commandArgs(TRUE)
library(epidisttree, lib.loc = if (nzchar(Sys.getenv("EDT_LIB"))) Sys.getenv("EDT_LIB"))
source("inst/dev/chronofix-comparison/design.R")
suppressPackageStartupMessages({library(epidist); library(brms)})
run <- filter(runs, setting == a[1], size == 300, rep == 1)
ll <- simulate_run(run)$observed
set.seed(1); n <- nrow(ll)
ll$group <- sample(rep_len(c("a", "b"), n))
ll$age <- sample(0:90, n, replace = TRUE)
ll$site <- sample(rep_len(sprintf("s%02d", 1:60), n))
terms <- c(none = "1", group = "1 + group", age = "1 + age", site = "1 + (1 | site)")
fam0 <- stats::Gamma(link = "log")
d <- as_epidist_tree_latent_model(ll, study_delays(), obs_date = setting_obs_date(run$setting), date_min = design$start, id = "id")
fam <- epidist_family(d, family = fam0); mus <- grep("^mu", fam$dpars, value = TRUE)
out <- lapply(terms, function(z) {
  f <- do.call(bf, lapply(mus, function(m) as.formula(paste(m, "~", z)))); fo <- epidist_formula(d, fam, f)
  init <- epidist_fit_args(epidist_transform_data_model(d, fam, fo), list(backend = "cmdstanr", chains = 1), fam, fo)$init[[1]]
  code <- lapply(c(plain = FALSE, prof = TRUE), function(p) {options(epidisttree.profile = p); as.character(epidist(d, formula = f, family = fam0, fn = make_stancode))})
  c(code, list(data = unclass(epidist(d, formula = f, family = fam0, fn = make_standata)), init = init))
})
saveRDS(out, "models.rds")
cat("BUILT", a, "people", n, "ages", length(unique(ll$age)), "sites", length(unique(ll$site)), "\n")
