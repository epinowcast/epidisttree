# Rscript waves.R VERSION SEED. Does a root curve that is too stiff for an
# outbreak with two waves bias the delays, perror and pmiss? VERSION: P3,
# poly(root_day, 3); P5, poly(root_day, 5); S, s(root_day, k = 4). All use the
# growth prior of this branch and no prior set here.
#
# Set before any fit.
# - One line list of 1000 people. First events grow by 8% a day for 30 days
#   and fall by 8% a day for 30 days, twice. The delays, pathways, pmiss 0.2
#   and perror 0.05 are those of the simulated outbreak of the real-time
#   article. Every date has happened by the extraction.
# - Sampling seeds 201 and 202 for each version, 4 chains of 1000 + 1000 on 4
#   cores, adapt_delta 0.8.
# - A fit is good if R-hat < 1.01, bulk and tail ESS >= 400 for every parameter
#   and there are no divergences.
# - The error of a quantity is the distance of its posterior median from the
#   value simulated, over its posterior sd under P5, averaged over the seeds.
# - If the error of the mean or sd of any delay is more than 0.5 larger under P3
#   than under P5, the help must tell users to raise the degree when there are
#   several waves. The default does not change over it.
# - The same number is reported for perror, pmiss and S, then the curve. If P5
#   is not a good fit in both seeds the comparison settles nothing.
# - Every fit is reported, and a miss is a miss. No prior is changed to pass.
#
# Added after those fits: version N, the natural spline of more.R, read by the
# same rule as P3.
v <- commandArgs(TRUE); suppressMessages({library(epidisttree); library(epidist); library(brms); library(posterior)})
s <- readLines("vignettes/articles/real-time.Rmd.orig"); from <- grep("^sim_delays <- ", s)[1]; ends <- cumsum(vapply(gregexpr("[(]", s[from:length(s)]), \(x) sum(x > 0), 1) - vapply(gregexpr("[)]", s[from:length(s)]), \(x) sum(x > 0), 1)); eval(parse(text = s[from:(from + which(ends == 0)[1] - 1)]))
day0 <- as.Date("2025-01-01"); rate <- c(0.08, -0.08, 0.08, -0.08)
phase <- lapply(1:4, function(i) { set.seed(i); simulate_epidisttree(250, sim_delays, mean = c(onsetreport = 4, onsethosp = 5, hospdeath = 10), sd = c(onsetreport = 2, onsethosp = 3, hospdeath = 5), start = day0 + 30 * (i - 1), end = day0 + 30 * i - 1, pgrowth = rate[i], pmiss = 0.2, perror = 0.05, date_min = day0, max_delay = 40) })
x <- do.call(rbind, lapply(1:4, function(i) transform(phase[[i]]$observed, id = paste(i, id)))); up <- exp(0.08 * (0:29)); true <- log(rep(c(up, rev(up)), 2)); true <- true - log(sum(exp(true)))
m <- as_epidist_tree_model(x, sim_delays, pathway = "pathway", obs_date = Inf, date_min = day0, id = "id")
curve <- list(P3 = lf(lroot ~ poly(root_day, 3)), P5 = lf(lroot ~ poly(root_day, 5)), S = lf(lroot ~ s(root_day, k = 4)))
W <- attr(m, "edt_W"); curve$N <- eval(substitute(lf(lroot ~ splines::ns(root_day, knots = K, Boundary.knots = B)), list(K = (W - 1) * (1:2) / 3, B = c(0, W - 1))))
get <- function(fn, ...) epidist(m, formula = bf(mu ~ 1, ppathhospital ~ 1) + curve[[v[1]]], family = lognormal(), backend = "cmdstanr", fn = fn, ...)
code <- strsplit(as.character(get(brms::make_stancode)), "\n")[[1]]; use <- grep("_lpdf\\((bs?|sds)_lroot", code, value = TRUE); cat("[prior]", trimws(use), "[data] people", nrow(x), "missing", mean(is.na(x[c("onset", "report")])), "window", attr(m, "edt_W"), sep = "\n"); stopifnot(sum(grepl("edt_growth_sd_", use)) == c(P3 = 3, P5 = 5, S = 1, N = 3)[[v[1]]]); print(phase[[1]]$true_delays); if (is.na(v[2])) quit()
fit <- get(brms::brm, chains = 4, cores = 4, iter = 2000, seed = as.integer(v[2]), refresh = 0, silent = 2, control = list(adapt_delta = 0.8)); dir.create("work", FALSE); id <- paste("waves", v[1], v[2], sep = "-"); saveRDS(fit, file.path("work", paste0(id, ".rds")))
d <- as_draws_array(fit); q <- summarise_draws(d, "rhat", "ess_bulk", "ess_tail"); n <- nuts_params(fit); g <- function(p) n$Value[n$Parameter == p]; w <- function(y, f) q$variable[f(y)]
cat("RESULT", id, "rhat", round(max(q$rhat, na.rm = TRUE), 4), w(q$rhat, which.max), "| bulk", round(min(q$ess_bulk, na.rm = TRUE)), w(q$ess_bulk, which.min), "| tail", round(min(q$ess_tail, na.rm = TRUE)), w(q$ess_tail, which.min), "| divergences", sum(g("divergent__")), "| gradients", sum(g("n_leapfrog__")), "| steps", signif(tapply(g("stepsize__"), n$Chain[n$Parameter == "stepsize__"], mean), 2), "\n")
y <- epidisttree_delay_summary_draws(fit); dm <- as_draws_matrix(d); lq <- matrix(as.numeric(dm[, grepl("^edt_lq", colnames(dm))]), nrow(dm)); prob <- \(p) as.numeric(plogis(dm[, p]))
saveRDS(list(delays = y, truth = phase[[1]]$true_delays, perror = prob("b_perror_Intercept"), pmiss = prob("b_pmiss_Intercept"), lq = lq, true = true), file.path("work", paste0(id, "-shown.rds")))
