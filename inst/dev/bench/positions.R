# Rscript positions.R VERSION LIST SEED, or `positions.R VERSION LIST data`, or
# `positions.R time`. VERSION main; one, the logit of each position on the scale
# of the delays; both, that and one position for the two cases of an event.
# The study's lists of 300 people. 4 chains of 1000 + 1000, package defaults.
#
# Set before any fit. A version passes if, against main:
# - on each list the ESS per gradient, warm-up included, is at least 1.3 times
#   (geometric mean of the two seeds) and at least 1 for each seed, both for the
#   smallest bulk ESS and for the median bulk ESS over parameters. It is divided
#   by the version's time per gradient over main's if that is above 1.
# - it has no more divergences on each list, over both seeds.
# - R-hat is at most 1.01 for every model parameter. Positions are reported.
# - each parameter's mean is within 0.1 posterior sd or 3 Monte Carlo standard
#   errors of main's.
# - no chain is stuck and no job reaches its limit.
# `both` is kept over `one` if it passes and has at least 1.15 times the ESS per
# gradient of `one` on each list, by both measures.
v <- commandArgs(TRUE); suppressMessages(library(cmdstanr)); dir.create("work", FALSE)
if (v[1] == "time") { r <- list(); for (k in c("18", "1")) { f <- lapply(c(main = "main", one = "one", both = "both"), function(x) { z <- readRDS(sprintf("work/data-%s-%s.rds", x, k)); m <- cmdstan_model(write_stan_file(z$code), force_recompile = TRUE); function(i) { s <- m$sample(z$data, init = z$init[1], chains = 1, seed = i, iter_warmup = 0, iter_sampling = 40, adapt_engaged = FALSE, step_size = 1e-4, max_treedepth = 5, refresh = 0, show_messages = FALSE, diagnostics = NULL); 1000 * s$time()$chains$sampling / sum(s$sampler_diagnostics()[, , "n_leapfrog__"]) } })
    t <- sapply(1:7, function(i) vapply(f[sample(3)], function(g) g(i), 0)[c("main", "one", "both")]); cat("RESULT time list", k, "ms a gradient, median of 7:", paste(rownames(t), signif(apply(t, 1, median), 4)), "| over main", signif(apply(t / rep(t["main", ], each = 3), 1, median), 3), "\n") }; quit() }
Sys.setenv(CC_SIZES = 300); source("inst/dev/chronofix-comparison/design.R"); suppressMessages({library(epidisttree); library(epidist); library(brms)})
ver <- v[1]; k <- as.integer(v[2]); d <- as_epidist_tree_latent_model(simulate_rep(300, k), study_delays(), obs_date = Inf, id = "id"); fam0 <- stats::Gamma(link = "log"); get <- function(fn) epidist(d, formula = bf(mu ~ 1), family = fam0, fn = fn)
fam <- epidist_family(d, family = fam0); form <- epidist_formula(d, fam, bf(mu ~ 1)); rows <- epidist_transform_data_model(d, fam, form); set.seed(rep_seed(300, k)); init <- epidist_fit_args(rows, list(backend = "cmdstanr", chains = 4), fam, form)$init; data <- unclass(get(make_standata)); code <- as.character(get(make_stancode))
want <- list(main = c("edt_u", "edt_w"), one = c("edt_zu", "edt_zw"), both = "edt_z")[[ver]]; stopifnot(all(want %in% names(init[[1]])), !any(setdiff(c("edt_u", "edt_w", "edt_zu", "edt_zw", "edt_z"), want) %in% names(init[[1]])))
cat("[data]", ver, "list", k, "rows", data$N, "starts", names(init[[1]]), "\n"); if (v[3] == "data") { saveRDS(list(data = data, code = code, init = init), sprintf("work/data-%s-%d.rds", ver, k)); quit() }
seed <- rep_seed(300, k) + 1e6 * as.integer(v[3]); m <- cmdstan_model(write_stan_file(code)); f <- m$sample(data, init = init, seed = seed, chains = 4, parallel_chains = 4, iter_warmup = 1000, iter_sampling = 1000, adapt_delta = 0.8, metric = "diag_e", save_warmup = TRUE, refresh = 500, output_dir = "work")
dr <- f$draws(); par <- grep("^(Intercept|bs_|sds_|zs_)", dimnames(dr)$variable, value = TRUE); s <- posterior::summarise_draws(dr, "mean", "sd", "rhat", "ess_bulk", "ess_tail", "mcse_mean"); own <- s[s$variable %in% par, ]; stopifnot(nrow(own) > 5); pos <- s[grepl("^edt_", s$variable), ]
g <- f$sampler_diagnostics(inc_warmup = TRUE); L <- g[, , "n_leapfrog__"]; tot <- sum(L); id <- paste(ver, k, v[3], sep = "-"); saveRDS(list(own = own, pos = pos, draws = f$draws(par), diag = g, time = f$time()), paste0("work/", id, ".rds")); unlink(list.files("work", "csv$", full.names = TRUE)); e <- own$ess_bulk; q <- function(x) signif(x, 3)
cat("RESULT", id, "| smallest bulk", round(min(e)), own$variable[which.min(e)], "median", round(median(e)), "tail", round(min(own$ess_tail)), "| per 1000 gradients: smallest", q(1000 * min(e) / tot), "median", q(1000 * median(e) / tot), "| gradients", tot, "first 100", sum(L[1:100, , ]), "rest of warm-up", sum(L[101:1000, , ]), "sampling", sum(L[1001:2000, , ]), "| a draw by chain", q(apply(L[1001:2000, , , drop = FALSE], 2, mean)), "| steps", q(as.numeric(g[1001, , "stepsize__"])), "| divergences", sum(g[1001:2000, , "divergent__"]), "| rhat own", round(max(own$rhat), 4), "positions", round(max(pos$rhat, na.rm = TRUE), 4), "| slowest chain min", round(max(f$time()$chains$total) / 60, 1), "\n")
