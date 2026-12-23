# Do random starts of the latent times work? For lists of 300, 600 and 1,000
# people, 200 random starts at each `init`, without Stan's retries, count those
# with a log density or gradient that is not finite. Then one fit of 300 people
# from `init = 0.1`: 4 chains of 1000 + 1000, package defaults.
suppressMessages({library(cmdstanr); library(epidisttree); library(epidist); library(brms)})
Sys.setenv(CC_SIZES = "300,600,1000"); source("inst/dev/chronofix-comparison/design.R")
dir.create("work", FALSE); m <- NULL
for (size in c(300, 600, 1000)) {
  d <- as_epidist_tree_latent_model(simulate_rep(size, 1), study_delays(), obs_date = Inf, id = "id")
  get <- function(fn) epidist(d, formula = bf(mu ~ 1), family = stats::Gamma(link = "log"), fn = fn)
  data <- unclass(get(make_standata)); code <- as.character(get(make_stancode))
  if (is.null(m)) { first <- code; m <- cmdstan_model(write_stan_file(code)) }
  stopifnot(identical(code, first))
  # One short run gives the number of unconstrained parameters.
  s <- m$sample(data, init = 0.01, chains = 1, seed = 1, iter_warmup = 20, iter_sampling = 1, refresh = 0, max_treedepth = 3, save_metric = TRUE)
  n <- length(s$inv_metric(matrix = FALSE)[[1]]); json <- write_stan_json(data, "work/data.json")
  for (r in c(0.1, 0.5, 2)) {
    set.seed(size); x <- matrix(runif(200 * n, -r, r), 200)
    write_stan_json(list(params_r = x), "work/start.json"); unlink("work/out.csv")
    out <- suppressWarnings(system2(m$exe_file(), c("log_prob", "unconstrained_params=work/start.json", "data", "file=work/data.json", "output", "file=work/out.csv"), stdout = TRUE, stderr = TRUE))
    if (!is.null(attr(out, "status"))) { cat(tail(out, 20), sep = "\n"); stop("log_prob failed") }
    y <- as.matrix(read.csv("work/out.csv", comment.char = "#")); stopifnot(nrow(y) == 200, ncol(y) == n + 1)
    cat("RESULT people", data$edt_Nu, "parameters", n, "init", r, "largest logit", round(r * sqrt(data$edt_Nu), 1), "| not finite", sum(rowSums(!is.finite(y)) > 0), "of 200\n")
  }
  if (size == 300) keep <- data
}
f <- m$sample(keep, init = 0.1, seed = 1, chains = 4, parallel_chains = 4, iter_warmup = 1000, iter_sampling = 1000, metric = "diag_e", refresh = 500)
v <- grep("^(Intercept|bs_|sds_|zs_)", dimnames(f$draws())$variable, value = TRUE); s <- posterior::summarise_draws(f$draws(v)); print(s, n = 50); d <- f$diagnostic_summary()
cat("RESULT fit from 0.1 | rhat", round(max(s$rhat), 4), "smallest bulk", round(min(s$ess_bulk)), "tail", round(min(s$ess_tail)), "| divergences", sum(d$num_divergent), "| at the depth limit", sum(d$num_max_treedepth), "\n")
