# Rscript ship.R DATA VERSION SEED. The fits the package would give with the
# growth prior of this branch and no prior set here. DATA: used or omitted, the
# day 70 line lists of the real-time article. VERSION: S, the default curve
# s(root_day, k = 4); P, poly(root_day, 3).
#
# Set before any fit, as for terms.R.
# - Seeds and settings are those of the earlier fits: 201 to 204 on used, 201
#   and 202 on omitted, 4 chains of 1000 + 1000, adapt_delta 0.8.
# - A fit is good if R-hat < 1.01, bulk and tail ESS >= 400 for every parameter
#   and there are no divergences.
# - A version samples as well as the trend smooth if all six fits are good and,
#   on each data set, the medians over seeds of the smallest bulk and smallest
#   tail ESS per gradient, warm-up left out, are at least 0.8 times those of
#   the trend smooth with the same prior on its slope.
# - Every fit is reported, and a miss is a miss. No prior is changed to pass.
v <- commandArgs(TRUE); what <- v[1]; ver <- v[2]; base_prior <- NULL; suppressMessages({library(epidisttree); library(epidist); library(brms)}); NULL
if (what == "list18") { Sys.setenv(CC_SIZES = 300); source("inst/dev/chronofix-comparison/design.R"); stopifnot(rep_seed(300, 18) == 20271235)
  m <- as_epidist_tree_model(simulate_rep(300, 18), study_delays(), obs_date = Inf, id = "id"); fam <- stats::Gamma(link = "log"); form <- function(l) bf(mu ~ 1) + l
} else if (what %in% c("September", "November")) { s <- readLines("vignettes/articles/ebola-real-time.Rmd.orig"); st <- grep("^```\\{r ", s); en <- vapply(st, \(i) i + which(s[(i + 1):length(s)] == "```")[1], 1); lab <- sub("^```\\{r ([^,}]+).*", "\\1", s[st])
  setwd("vignettes/articles"); for (k in which(lab %in% c("packages", "helpers", "ebola-data"))) eval(parse(text = s[(st[k] + 1):(en[k] - 1)]), globalenv()); setwd("../.."); x <- purrr::pluck(ebola_cuts, what, "real-time, adjusted")
  m <- as_epidist_tree_model(x$cases, ebola_delays, pathway = "pathway", obs_date = x$obs_date, entry = "case_report", id = "id"); fam <- stats::Gamma(link = "log"); form <- function(l) ebola_formula + l; base_prior <- ebola_prior
} else { s <- readLines("vignettes/articles/real-time.Rmd.orig"); st <- grep("^```\\{r ", s); en <- vapply(st, \(i) i + which(s[(i + 1):length(s)] == "```")[1], 1)
  stop_at <- grep("^```\\{r sim-fit, ", s); lab <- sub("^```\\{r ([^,}]+).*", "\\1", s[st])
  for (k in which(st < stop_at & !lab %in% c("setup", "epicurve", "epicurve-plot", "sim-fit-fast"))) eval(parse(text = s[(st[k] + 1):(en[k] - 1)]), globalenv())
  x <- purrr::pluck(sim_cuts, "70", "real-time, adjusted"); args <- list(x$cases, sim_delays, pathway = "pathway", obs_date = x$obs_date, date_min = sim_start, entry = "report", id = "id"); if (what == "used") args$last_contact <- x$last_contact
  m <- do.call(as_epidist_tree_model, args); fam <- lognormal(); form <- function(l) bf(mu ~ 1, ppathhospital ~ 1) + l }
curve <- list(S = lf(lroot ~ s(root_day, k = 4)), P = lf(lroot ~ poly(root_day, 3)))
get <- function(ver, fn, ...) epidist(m, formula = form(curve[[ver]]), family = fam, backend = "cmdstanr", fn = fn, ...)
seed <- as.integer(v[3]); a <- unclass(get(ver, brms::make_standata)); pr <- get(ver, brms::get_prior); code <- strsplit(as.character(get(ver, brms::make_stancode)), "\n")[[1]]; use <- grep("_lpdf\\((bs?|sds)_lroot", code, value = TRUE); cat("[prior]", trimws(use), sep = "\n"); print(unlist(a[grep("^edt_growth_sd_", names(a))])); stopifnot(sum(grepl("edt_growth_sd_", use)) == c(S = 1, P = 3)[[ver]]); if (is.na(seed)) quit()
fit <- get(ver, brms::brm, chains = 4, cores = 4, iter = 2000, seed = seed, refresh = 0, silent = 2, control = list(adapt_delta = 0.8)); dir.create("work", FALSE)
id <- paste(what, ver, seed, "ship", sep = "-"); saveRDS(fit, file.path("work", paste0(id, ".rds"))); library(posterior); d <- as_draws_array(fit); s <- summarise_draws(d, "rhat", "ess_bulk", "ess_tail"); n <- nuts_params(fit); g <- function(p) n$Value[n$Parameter == p]; tm <- rstan::get_elapsed_time(fit$fit); L <- sum(g("n_leapfrog__")); w <- function(x, f) s$variable[f(x)]
cat("RESULT", id, "rhat", round(max(s$rhat, na.rm = TRUE), 4), w(s$rhat, which.max), "| bulk", round(min(s$ess_bulk, na.rm = TRUE)), w(s$ess_bulk, which.min), "| tail", round(min(s$ess_tail, na.rm = TRUE)), w(s$ess_tail, which.min), "| divergences", sum(g("divergent__")), "| gradients", L, "| per 1000 gradients bulk", signif(1000 * min(s$ess_bulk, na.rm = TRUE) / L, 3), "tail", signif(1000 * min(s$ess_tail, na.rm = TRUE) / L, 3), "| slowest chain s: warm-up", round(max(tm[, 1])), "sampling", round(max(tm[, 2])), "| steps", signif(tapply(g("stepsize__"), n$Chain[n$Parameter == "stepsize__"], mean), 2), "\n")
saveRDS(epidisttree_delay_summary_draws(fit), file.path("work", paste0(id, "-delays.rds")))
