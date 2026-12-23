# Rscript terms.R DATA VERSION SEED. Can ordinary terms replace the trend smooth
# (version C of ridge.R) as the default root curve? DATA: used or omitted, the
# day 70 line lists of the real-time article. VERSION:
# N root_trend + root_bend + root_twist, uncorrelated over the window, normal
#   priors on the bends.
# L the same with double exponential priors of the same sd.
# P poly(root_day, 3) as brms builds it on all rows, normal priors.
# The trend has the flat prior it has now in every version.
#
# `slope` as a fourth argument adds a prior on the slope, normal(0, 0.25) on
# growth per day, in every version, and allows C, the trend smooth itself.
# - It is the prior of `pgrowth`, proposed in #822 before any of these fits: 95%
#   of it is a doubling or halving every 1.4 days or slower, beyond any outbreak
#   this package is meant for. For a column that changes by c a day its sd is
#   0.25 / c. For poly() it is on the first term, the straight line.
# - Each version is judged by the rule below, against C with the same prior.
# - Stan's random starts are not changed.
#
# Set before any fit.
# - Prior scales: the sd that the present default, s(root_day, k = 4) with
#   sds ~ normal(0, 1), gives the quadratic and the cubic part of the log curve
#   over the window, worked out from its columns alone. No fit is used.
# - Seeds, chains and settings are those of the six fits of C: 201 to 204 on
#   used, 201 and 202 on omitted, 4 chains of 1000 + 1000, adapt_delta 0.8.
# - A fit is good if R-hat < 1.01, bulk and tail ESS >= 400 for every parameter
#   and there are no divergences.
# - A version samples as well as C if all six fits are good and, on each data
#   set, the medians over seeds of the smallest bulk and of the smallest tail
#   ESS per gradient, warm-up left out as for C, are at least 0.8 times C's.
# - A version gives the same answers as C if the mean of every delay's mean and
#   sd is within 0.1 posterior sd or 3 Monte Carlo standard errors of C's, and
#   the mean log curve is within 0.3 posterior sd on every day. A larger move
#   is reported as one, not as an error, since the prior is not the same.
# - N, L and P are all reported whatever they show, and no scale is changed.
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
cols <- lf(lroot ~ root_trend + root_bend + root_twist); curve <- list(N = cols, L = cols, P = lf(lroot ~ poly(root_day, 3)), now = lf(lroot ~ s(root_day, k = 4)))
suppressMessages(source("inst/dev/bench/oth.R")); curve$C <- lf(lroot ~ s(root_day, k = 4, bs = "oth")); get <- function(ver, fn, ...) epidist(m, formula = form(curve[[ver]]), family = fam, backend = "cmdstanr", fn = fn, ...)
a <- unclass(get("now", brms::make_standata)); win <- a$vreal1 == 0; W <- sum(win); P <- unclass(poly(seq_len(W), 3))[, 1:3]; s <- sqrt(rowSums(crossprod(P[, 2:3], a$Zs_lroot_1_1[win, ])^2))
slope <- v[4] %in% "slope"; if (ver == "C") { X <- unclass(get("C", brms::make_standata))$Xs_lroot[win, , drop = FALSE]; colnames(X) <- "sroot_day_1"; s <- NA } else { X <- unclass(get(ver, brms::make_standata))$X_lroot[win, -1]; stopifnot(ncol(X) == 3); scale <- s / abs(colSums(P[, 2:3] * X[, 2:3])); coefs <- subset(as.data.frame(get(ver, brms::get_prior)), dpar == "lroot" & class == "b" & nzchar(coef))$coef; stopifnot(setequal(coefs, colnames(X))); dens <- if (ver == "L") sprintf("double_exponential(0, %.8g)", scale / sqrt(2)) else sprintf("normal(0, %.8g)", scale) }
per_day <- abs(X[W, 1] - X[1, 1]) / (W - 1); stopifnot(isTRUE(all.equal(abs(diff(X[order(X[, 1]), 1])), rep(per_day, W - 1), tolerance = 1e-6, check.attributes = FALSE))); sp <- sprintf("normal(0, %.8g)", 0.25 / per_day); if (ver == "C") { stopifnot(slope); dens <- NULL }
cat("[data]", what, ver, "rows", a$N, "days", W, "| sd of the quadratic and cubic", signif(s, 4), "| priors", colnames(X)[-1], dens, "| slope prior", if (slope) sp else "flat", "\n"); dir.create("work", FALSE); if (v[3] == "dry") quit()
seed <- as.integer(v[3]); pr <- c(if (!is.null(dens)) prior_string(dens, class = "b", coef = colnames(X)[2:3], dpar = "lroot"), if (slope) prior_string(sp, class = "b", coef = colnames(X)[1], dpar = "lroot")); if (ver == "C") pr <- prior_string(sp, class = "b", coef = "sroot_day_1", dpar = "lroot"); code <- get(ver, brms::make_stancode, prior = pr); stopifnot(!slope || any(grepl(sub("normal(", "lroot[1] | ", sp, fixed = TRUE), code, fixed = TRUE)))
fit <- get(ver, brms::brm, prior = pr, chains = 4, cores = 4, iter = 2000, seed = seed, refresh = 0, silent = 2, control = list(adapt_delta = 0.8)); print(subset(prior_summary(fit), dpar == "lroot"))
id <- paste(c(what, ver, seed, if (slope) "slope"), collapse = "-"); saveRDS(fit, file.path("work", paste0(id, ".rds"))); library(posterior); d <- as_draws_array(fit); s <- summarise_draws(d, "rhat", "ess_bulk", "ess_tail"); n <- nuts_params(fit); g <- function(p) n$Value[n$Parameter == p]; tm <- rstan::get_elapsed_time(fit$fit); L <- sum(g("n_leapfrog__")); w <- function(x, f) s$variable[f(x)]
k <- if (ver == "C") "bs_lroot_sroot_day_1" else paste0("b_lroot_", colnames(X)[1]); by_chain <- signif(colMeans(d[, , k]) * per_day * sign(X[which.max(X[, 1]), 1]), 3)
cat("RESULT", id, "rhat", round(max(s$rhat, na.rm = TRUE), 4), w(s$rhat, which.max), "| bulk", round(min(s$ess_bulk, na.rm = TRUE)), w(s$ess_bulk, which.min), "| tail", round(min(s$ess_tail, na.rm = TRUE)), w(s$ess_tail, which.min), "| divergences", sum(g("divergent__")), "| gradients", L, "| per 1000 gradients bulk", signif(1000 * min(s$ess_bulk, na.rm = TRUE) / L, 3), "tail", signif(1000 * min(s$ess_tail, na.rm = TRUE) / L, 3), "| slowest chain s: warm-up", round(max(tm[, 1])), "sampling", round(max(tm[, 2])), "| slope a day by chain", by_chain, "| steps", signif(tapply(g("stepsize__"), n$Chain[n$Parameter == "stepsize__"], mean), 2), "\n")
saveRDS(epidisttree_delay_summary_draws(fit), file.path("work", paste0(id, "-delays.rds")))
