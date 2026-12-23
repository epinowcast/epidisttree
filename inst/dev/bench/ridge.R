# Rscript ridge.R DATA VERSION SEED, or `ridge.R DATA density`. Run from the root.
# DATA: used, omitted (day 70 of the real-time article, with and without last
# contact dates) or list18 (the study, 300 people, where main samples well).
# VERSION: A main; B normal(0, 0.25 growth per day) on the curve's slope; C the
# bends made orthogonal to the slope over the days, flat slope prior.
#
# Set before any fit. 4 chains of 1000 + 1000, adapt_delta 0.8, all versions.
# - A fit is good if R-hat < 1.01, bulk and tail ESS >= 400 for every
#   parameter, and it has no divergences.
# - B or C improves on A on a data set if the median over seeds of the smallest
#   bulk ESS per gradient and of the smallest tail ESS per gradient are both at
#   least 1.5 times A's, and it has at most half of A's divergences in total.
# - B does harm on list18 if either ratio is below 0.8, if it has more
#   divergences than A, or if a fit is not good for a seed where A's is.
# - Added before its fits: C on list18 is judged by the same harm rule as B. On
#   the Ebola lists (September, November), two seeds, C improves on A by the
#   rule above. A and C run on the same main, with the article's own priors.
# - C must have A's posterior: means of delays, probabilities and curve within
#   0.1 posterior sd or 3 Monte Carlo standard errors. A move under B is
#   reported if it is over 0.1 posterior sd.
# Prediction from the saved day 70 draws: the slope prior's sd is about 100
# against a slope of 17 with sd 2, so B should match A. Shifting the slope takes
# its correlation with the first bend from -0.92 to about 0.
v <- commandArgs(TRUE); what <- v[1]; ver <- v[2]; base_prior <- NULL; suppressMessages({library(epidisttree); library(epidist); library(brms)}); source("inst/dev/bench/oth.R")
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
curve <- list(A = lf(lroot ~ s(root_day, k = 4)), C = lf(lroot ~ s(root_day, k = 4, bs = "oth"))); curve$B <- curve$A
get <- function(ver, fn, ...) epidist(m, formula = form(curve[[ver]]), family = fam, backend = "cmdstanr", fn = fn, ...)
a <- get("A", brms::make_standata); days <- sort(unique(signif(a$Xs_lroot[, 1], 10))); step <- diff(days); stopifnot(max(step) - min(step) < 1e-6 * max(step)) # a row for every day
per_day <- max(step); sd_b <- 0.25 / per_day
cat("[data]", what, "rows", a$N, "days", length(days), "max_delay", attr(m, "max_delay"), "| slope column", signif(sum(a$Xs_lroot[, 1]^2), 6), "| slope prior sd", signif(sd_b, 5), "\n"); dir.create("work", FALSE)
if (ver == "density") { c0 <- get("C", brms::make_standata); same <- setdiff(names(a), c("Zs_lroot_1_1")); stopifnot(identical(names(a), names(c0)), all(vapply(same, function(n) isTRUE(all.equal(a[[n]], c0[[n]], check.attributes = FALSE, tolerance = 1e-12)), TRUE)))
  ca <- get("A", brms::make_stancode); stopifnot(identical(as.character(ca), as.character(get("C", brms::make_stancode)))); D <- a$Zs_lroot_1_1 - c0$Zs_lroot_1_1; X <- a$Xs_lroot; tilt <- solve(crossprod(X), crossprod(X, D)); stopifnot(max(abs(D - X %*% tilt)) < 1e-10)
  f <- lapply(list(a, c0), function(d) { mod <<- cmdstanr::cmdstan_model(cmdstanr::write_stan_file(ca), force_recompile = TRUE); z <- mod$sample(unclass(d), chains = 1, iter_warmup = 100, iter_sampling = 20, seed = 1, refresh = 0); z$init_model_methods(); z })
  pars <- names(mod$variables()$parameters); dr <- posterior::as_draws_df(f[[1]]$draws()); gap <- c(); wrong <- c()
  for (i in 1:20) { p <- lapply(setNames(nm = pars), function(n) as.array(unlist(dr[i, grepl(paste0("^", n, "(\\[|$)"), names(dr))], use.names = FALSE))); for (n in pars) if (!length(mod$variables()$parameters[[n]]$dimensions) || mod$variables()$parameters[[n]]$dimensions == 0) p[[n]] <- as.numeric(p[[n]])
    p$bs_lroot <- p$bs_lroot + rnorm(1, 0, 2); q <- p; q$bs_lroot <- p$bs_lroot + as.array(sum(tilt * as.numeric(p$sds_lroot_1) * as.numeric(p$zs_lroot_1_1))); la <- f[[1]]$log_prob(f[[1]]$unconstrain_variables(p)); gap[i] <- f[[2]]$log_prob(f[[2]]$unconstrain_variables(q)) - la; wrong[i] <- f[[2]]$log_prob(f[[2]]$unconstrain_variables(p)) - la }
  cat("[density]", what, "same Stan code, same data but the bends | largest gap at 20 points", signif(max(abs(gap)), 3), "| without the shift", signif(range(wrong), 3), "\n"); stopifnot(max(abs(gap)) < 1e-6); quit() }
seed <- as.integer(v[3]); pr <- if (ver == "B") prior_string(sprintf("normal(0, %.10g)", sd_b), class = "b", coef = "sroot_day_1", dpar = "lroot")
if (!is.null(base_prior)) pr <- if (is.null(pr)) base_prior else c(base_prior, pr)
fit <- get(ver, brms::brm, prior = pr, chains = 4, cores = 4, iter = 2000, seed = seed, refresh = 0, silent = 2, control = list(adapt_delta = 0.8)); print(subset(prior_summary(fit), dpar == "lroot"))
id <- paste(what, ver, seed, sep = "-"); saveRDS(fit, file.path("work", paste0(id, ".rds"))); library(posterior); d <- as_draws_array(fit); s <- summarise_draws(d, "rhat", "ess_bulk", "ess_tail"); n <- nuts_params(fit); g <- function(p) n$Value[n$Parameter == p]; tm <- rstan::get_elapsed_time(fit$fit); z <- as_draws_df(d); b <- z$bs_lroot_sroot_day_1; b1 <- z[["s_lroot_sroot_day_1[1]"]]; L <- sum(g("n_leapfrog__")); w <- function(x, f) s$variable[f(x)]
cat("RESULT", id, "rhat", round(max(s$rhat, na.rm = TRUE), 4), w(s$rhat, which.max), "| bulk", round(min(s$ess_bulk, na.rm = TRUE)), w(s$ess_bulk, which.min), "| tail", round(min(s$ess_tail, na.rm = TRUE)), w(s$ess_tail, which.min), "| divergences", sum(g("divergent__")), "| gradients", L, "| per 1000 gradients bulk", signif(1000 * min(s$ess_bulk, na.rm = TRUE) / L, 3), "tail", signif(1000 * min(s$ess_tail, na.rm = TRUE) / L, 3), "| slowest chain s: warm-up", round(max(tm[, 1])), "sampling", round(max(tm[, 2])), "| cor slope bend", round(cor(b, b1), 2), "| steps", signif(tapply(g("stepsize__"), n$Chain[n$Parameter == "stepsize__"], mean), 2), "\n")
dd <- epidisttree_delay_summary_draws(fit); saveRDS(dd, file.path("work", paste0(id, "-delays.rds")))
