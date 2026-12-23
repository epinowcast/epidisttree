# Rscript more.R DATA VERSION SEED. Is poly(root_day, 3) as good a default as it
# was on the day 70 line lists? The fits the package would give with the growth
# prior of this branch and no prior set here for the curve. DATA: list18, line
# list 18 of 300 people of the chronofix study; September or November, the
# adjusted model of the Ebola real-time article at that cut, with the article's
# formula and priors. VERSION: S, s(root_day, k = 4); P, poly(root_day, 3).
#
# Set before any fit.
# - list18: P only, seeds 201 to 204. The fits of S with the same prior on its
#   slope and the same seeds were 3 good of 4.
# - Ebola: S and P, seeds 201 and 202, at both cuts. Without a prior on its
#   slope S missed at both, and so did the trend smooth in November, so no cut
#   is left out.
# - 4 chains of 1000 + 1000 on 4 cores, adapt_delta 0.8.
# - A fit is good if R-hat < 1.01, bulk and tail ESS >= 400 for every parameter
#   and there are no divergences.
# - Delays, CFR and curve are the same in both versions if each median moves by
#   less than 0.3 posterior sd of S, as before. A larger move is reported with
#   its size. It is not an error by itself, as the two priors differ. If S is
#   not a good fit, its summaries are shown but settle nothing.
# - Every fit is reported, and a miss is a miss. No prior is changed to pass.
#
# Added after the fits of S and P, and before any of N: version N, a natural
# spline with 3 terms, on the data, seeds, settings and rule used for P. Its
# knots are at a third and two thirds of the window, and the boundary knots at
# its ends. ns(root_day, 3) would put them there if each day had one row, but
# the rows of the people are all on day 0, so it fails or crowds the knots
# there. DATA can also be used or omitted, as in ship.R. A move of N is in
# posterior sd of S, and of P as S is often not a good fit.
v <- commandArgs(TRUE); what <- v[1]; ver <- v[2]; base_prior <- NULL; suppressMessages({library(epidisttree); library(epidist); library(brms)}); NULL
if (what == "list18") { Sys.setenv(CC_SIZES = 300); source("inst/dev/chronofix-comparison/design.R"); stopifnot(rep_seed(300, 18) == 20271235)
  m <- as_epidist_tree_model(simulate_rep(300, 18), study_delays(), obs_date = Inf, id = "id"); fam <- stats::Gamma(link = "log"); form <- function(l) bf(mu ~ 1) + l
} else if (what %in% c("September", "November")) { s0 <- s <- readLines("vignettes/articles/ebola-real-time.Rmd.orig"); st <- grep("^```\\{r ", s); en <- vapply(st, \(i) i + which(s[(i + 1):length(s)] == "```")[1], 1); lab <- sub("^```\\{r ([^,}]+).*", "\\1", s[st])
  setwd("vignettes/articles"); for (k in which(lab %in% c("packages", "helpers", "ebola-data"))) eval(parse(text = s[(st[k] + 1):(en[k] - 1)]), globalenv()); setwd("../.."); x <- purrr::pluck(ebola_cuts, what, "real-time, adjusted")
  m <- as_epidist_tree_model(x$cases, ebola_delays, pathway = "pathway", obs_date = x$obs_date, entry = "case_report", id = "id"); fam <- stats::Gamma(link = "log"); form <- function(l) ebola_formula + l; base_prior <- ebola_prior
} else { s <- readLines("vignettes/articles/real-time.Rmd.orig"); st <- grep("^```\\{r ", s); en <- vapply(st, \(i) i + which(s[(i + 1):length(s)] == "```")[1], 1)
  stop_at <- grep("^```\\{r sim-fit, ", s); lab <- sub("^```\\{r ([^,}]+).*", "\\1", s[st])
  for (k in which(st < stop_at & !lab %in% c("setup", "epicurve", "epicurve-plot", "sim-fit-fast"))) eval(parse(text = s[(st[k] + 1):(en[k] - 1)]), globalenv())
  x <- purrr::pluck(sim_cuts, "70", "real-time, adjusted"); args <- list(x$cases, sim_delays, pathway = "pathway", obs_date = x$obs_date, date_min = sim_start, entry = "report", id = "id"); if (what == "used") args$last_contact <- x$last_contact
  m <- do.call(as_epidist_tree_model, args); fam <- lognormal(); form <- function(l) bf(mu ~ 1, ppathhospital ~ 1) + l }
curve <- list(S = lf(lroot ~ s(root_day, k = 4)), P = lf(lroot ~ poly(root_day, 3)))
W <- attr(m, "edt_W"); curve$N <- eval(substitute(lf(lroot ~ splines::ns(root_day, knots = K, Boundary.knots = B)), list(K = (W - 1) * (1:2) / 3, B = c(0, W - 1))))
get <- function(ver, fn, ...) epidist(m, formula = form(curve[[ver]]), family = fam, prior = base_prior, backend = "cmdstanr", fn = fn, ...)
cat("[versions] brms", as.character(packageVersion("brms")), "cmdstan", cmdstanr::cmdstan_version(), R.version$platform, "window", attr(m, "edt_W"), "\n"); seed <- as.integer(v[3]); a <- unclass(get(ver, brms::make_standata)); pr <- get(ver, brms::get_prior); code <- strsplit(as.character(get(ver, brms::make_stancode)), "\n")[[1]]; use <- grep("_lpdf\\((bs?|sds)_lroot", code, value = TRUE); cat("[prior]", trimws(use), sep = "\n"); print(unlist(a[grep("^edt_growth_sd_", names(a))])); stopifnot(sum(grepl("edt_growth_sd_", use)) == c(S = 1, P = 3, N = 3)[[ver]]); if (is.na(seed)) quit()
fit <- get(ver, brms::brm, chains = 4, cores = 4, iter = 2000, seed = seed, refresh = 0, silent = 2, control = list(adapt_delta = 0.8)); dir.create("work", FALSE)
id <- paste(what, ver, seed, "more", sep = "-"); saveRDS(fit, file.path("work", paste0(id, ".rds"))); library(posterior); d <- as_draws_array(fit); s <- summarise_draws(d, "rhat", "ess_bulk", "ess_tail"); n <- nuts_params(fit); g <- function(p) n$Value[n$Parameter == p]; tm <- rstan::get_elapsed_time(fit$fit); L <- sum(g("n_leapfrog__")); w <- function(x, f) s$variable[f(x)]
cat("RESULT", id, "rhat", round(max(s$rhat, na.rm = TRUE), 4), w(s$rhat, which.max), "| bulk", round(min(s$ess_bulk, na.rm = TRUE)), w(s$ess_bulk, which.min), "| tail", round(min(s$ess_tail, na.rm = TRUE)), w(s$ess_tail, which.min), "| divergences", sum(g("divergent__")), "| gradients", L, "| per 1000 gradients bulk", signif(1000 * min(s$ess_bulk, na.rm = TRUE) / L, 3), "tail", signif(1000 * min(s$ess_tail, na.rm = TRUE) / L, 3), "| slowest chain s: warm-up", round(max(tm[, 1])), "sampling", round(max(tm[, 2])), "| steps", signif(tapply(g("stepsize__"), n$Chain[n$Parameter == "stepsize__"], mean), 2), "\n")
saveRDS(epidisttree_delay_summary_draws(fit), file.path("work", paste0(id, "-delays.rds")))
if (what %in% c("September", "November")) { for (k in which(lab %in% c("ebola-estimates-plot", "ebola-other-plot"))) for (z in parse(text = s0[(st[k] + 1):(en[k] - 1)])) if (as.character(z[[1]])[1] == "<-" && as.character(z[[2]])[1] %in% c("ebola_means", "ebola_other")) { z[[3]] <- parse(text = gsub("ndraws = 500", "ndraws = 4000", deparse(z[[3]]), fixed = TRUE))[[1]]; eval(z, globalenv()) }
  saveRDS(list(delays = ebola_means(fit), other = ebola_other(fit)), file.path("work", paste0(id, "-shown.rds"))) }
