# Fits epidisttree and chronofix to every replicate and saves one summary per
# fit under `$CC_OUT/fits` (default `results/fits`). Fits already saved are
# skipped, so an interrupted run resumes where it stopped.
#
# Run from any folder with `Rscript fit.R`. `CC_CORES` is the number of fits
# that run at once, each on one core (default: the cores available). The
# design, and the `CC_*` variables that shrink it for a smoke test, are in
# `design.R`. `CC_TOOLS` (default `epidisttree,latent,chronofix`) limits the
# tools. `latent` is epidisttree's latent model.
args <- commandArgs(FALSE)
here <- dirname(sub("^--file=", "", args[grepl("^--file=", args)][1]))
source(file.path(here, "design.R"))
library(epidisttree)
library(epidist)
library(brms)
library(posterior)

out_dir <- Sys.getenv("CC_OUT", unset = file.path(here, "results"))
fit_dir <- file.path(out_dir, "fits")
dir.create(fit_dir, showWarnings = FALSE, recursive = TRUE)
n_cores <- as.integer(
  Sys.getenv("CC_CORES", unset = parallelly::availableCores())
)
delays <- study_delays()

# The posterior summary, effective sample size and truth of each parameter.
# `draws` is a list of vectors of draws, the chains one after another.
summarise_draws_by <- function(draws, truth, chains) {
  bounds <- c((1 - design$interval) / 2, (1 + design$interval) / 2)
  out <- imap(draws, \(x, name) {
    q <- quantile(x, bounds, names = FALSE)
    return(tibble(
      parameter = name, truth = truth[[name]], median = median(x),
      lower = q[1], upper = q[2],
      ess = posterior::ess_bulk(matrix(x, ncol = chains)),
      rhat = posterior::rhat(matrix(x, ncol = chains))
    ))
  })
  return(bind_rows(out))
}

delay_names <- design$true_delays$delay
truth <- c(
  setNames(design$true_delays$mean, paste0("mean_", delay_names)),
  setNames(design$true_delays$sd, paste0("sd_", delay_names)),
  perror = design$perror
)

# epidisttree with its defaults, or its latent model with the same
# sampler settings. brms names the Stan file after a hash of its
# code, so fits whose code is the same share one compiled model in a session.
fit_epidisttree <- function(sim, seed, chains = design$edt_chains,
                            iter = design$edt_iter, latent = FALSE) {
  prepare <- if (latent) as_epidist_tree_latent_model else as_epidist_tree_model
  model_data <- prepare(sim, delays, obs_date = Inf, id = "id")
  return(epidist(
    model_data,
    formula = bf(mu ~ 1), family = stats::Gamma(link = "log"),
    backend = "cmdstanr", chains = chains, cores = 1, iter = iter,
    seed = seed, refresh = 0, silent = 2
  ))
}

summarise_epidisttree <- function(fit) {
  # The delays are named by their end event, as in `delay_names`.
  delay_draws <- epidisttree_delay_summary_draws(fit) |>
    filter(to %in% delay_names)
  perror <- epidisttree_prob_draws(fit) |>
    group_by(.draw) |>
    summarise(perror = mean(perror))
  draws <- c(
    split(delay_draws$mean, paste0("mean_", delay_draws$to)),
    split(delay_draws$sd, paste0("sd_", delay_draws$to)),
    list(perror = perror$perror)
  )
  np <- nuts_params(fit)
  out <- summarise_draws_by(draws[names(truth)], truth, design$edt_chains)
  attr(out, "seconds") <- sum(rowSums(rstan::get_elapsed_time(fit$fit)))
  attr(out, "divergences") <- sum(subset(np, Parameter == "divergent__")$Value)
  return(out)
}

# chronofix with the settings of the Ebola article, on one core.
fit_chronofix <- function(sim, seed) {
  cf_data <- sim |>
    transmute(id, group = "all", across(all_of(design$events), as.character)) |>
    chronofix::chronofix_prepare_data(id = "id")
  delay_map <- data.frame(
    from = c("onset", "onset", "hosp"), to = c("report", "hosp", "death"),
    group = "all", distribution = "gamma"
  )
  control <- chronofix::chronofix_mcmc_control(
    n_steps = design$cf_steps, burnin = design$cf_burnin,
    thinning_factor = design$cf_thin, date_buffer = design$cf_buffer,
    n_chains = design$cf_chains, parallel = FALSE
  )
  hyper <- chronofix::chronofix_hyperparameters(
    gamma_shape_prior_shape = 1, gamma_shape_prior_rate = 0.1,
    gamma_mean_prior_shape = 2, gamma_mean_prior_scale = 10
  )
  set.seed(seed)
  started <- Sys.time()
  fit <- chronofix::chronofix_mcmc(cf_data, delay_map, hyper, control = control)
  seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  pars <- t(fit$pars)
  i <- seq_along(delay_names)
  mean_k <- \(k) pars[, paste0("delay", k, "_mean")]
  # chronofix's gamma has rate shape / mean, so sd is mean / sqrt(shape).
  sd_k <- \(k) mean_k(k) / sqrt(pars[, paste0("delay", k, "_shape")])
  draws <- c(
    setNames(map(i, mean_k), paste0("mean_", delay_names)),
    setNames(map(i, sd_k), paste0("sd_", delay_names)),
    list(perror = unname(pars[, "prob_error"]))
  )
  out <- summarise_draws_by(draws[names(truth)], truth, design$cf_chains)
  attr(out, "seconds") <- seconds
  attr(out, "divergences") <- NA_integer_
  return(out)
}

# The fits to run: every tool, size and replicate not yet saved.
jobs <- expand_grid(
  tool = strsplit(
    Sys.getenv("CC_TOOLS", unset = "epidisttree,latent,chronofix"), ","
  )[[1]],
  size = design$sizes,
  rep = seq_len(design$reps)
) |>
  mutate(path = file.path(fit_dir, sprintf("%s-%d-%02d.rds", tool, size, rep))) |>
  filter(!file.exists(path))
cat(nrow(jobs), "fits to run, up to", n_cores, "at once\n")
cat("design:", paste(
  names(design), "=",
  vapply(design, \(x) paste(format(x), collapse = ","), character(1)),
  collapse = "; "
), "\n")

# The arms must fit through `epidist()`, so that the package's defaults
# (metric, adapt_delta where it sets one, and the starting values) are the
# ones measured. This checks that `epidist_fit_args()` sets the metric and
# the starting values for the data of the first job.
check_package_defaults <- function(sim, latent) {
  prepare <- if (latent) as_epidist_tree_latent_model else as_epidist_tree_model
  model_data <- prepare(sim, delays, obs_date = Inf, id = "id")
  family <- epidist_family(model_data, family = stats::Gamma(link = "log"))
  formula <- epidist_formula(model_data, family, bf(mu ~ 1))
  transformed <- epidist_transform_data_model(model_data, family, formula)
  args <- epidist_fit_args(
    transformed, list(backend = "cmdstanr", chains = 1), family, formula
  )
  stopifnot(
    !is.null(args$init), !is.null(args$init[[1]]),
    !is.null(args$metric)
  )
  cat(
    if (latent) "latent" else "epidisttree", "defaults: metric",
    args$metric, "adapt_delta",
    if (is.null(args$adapt_delta)) "default" else args$adapt_delta, "init",
    paste(names(args$init[[1]]), collapse = ","), "\n"
  )
}
for (tool in intersect(c("epidisttree", "latent"), jobs$tool)) {
  first <- jobs[jobs$tool == tool, ][1, ]
  check_package_defaults(
    simulate_rep(first$size, first$rep),
    latent = tool == "latent"
  )
}

# Compile the model once, with a short fit, before the fits are forked. They
# share its tempdir and so its compiled model.
for (tool in intersect(c("epidisttree", "latent"), jobs$tool)) {
  started <- Sys.time()
  first <- jobs[jobs$tool == tool, ][1, ]
  invisible(fit_epidisttree(
    simulate_rep(first$size, first$rep),
    seed = 1, chains = 1, iter = 100, latent = tool == "latent"
  ))
  cat("compiled the", tool, "model in", format(Sys.time() - started), "\n")
}

run_job <- function(i) {
  job <- jobs[i, ]
  sim <- simulate_rep(job$size, job$rep)
  seed <- rep_seed(job$size, job$rep)
  res <- tryCatch(
    if (job$tool != "chronofix") {
      summarise_epidisttree(
        fit_epidisttree(sim, seed, latent = job$tool == "latent")
      )
    } else {
      fit_chronofix(sim, seed)
    },
    error = \(e) e
  )
  if (inherits(res, "error")) {
    cat("FAILED", job$tool, job$size, job$rep, conditionMessage(res), "\n")
    return(FALSE)
  }
  out <- res |>
    mutate(
      tool = job$tool, size = job$size, rep = job$rep, n_rows = nrow(sim),
      seconds = attr(res, "seconds"), divergences = attr(res, "divergences")
    )
  saveRDS(out, job$path)
  cat("done", job$tool, job$size, job$rep, round(attr(res, "seconds")), "s\n")
  return(TRUE)
}

# The largest fits first, so the last to finish are the short ones.
done <- parallel::mclapply(
  order(-jobs$size, jobs$tool), run_job,
  mc.cores = n_cores, mc.preschedule = FALSE
)
cat(
  "Stan files compiled:",
  length(list.files(tempdir(), pattern = "[.]stan$", recursive = TRUE)), "\n"
)
cat("finished,", sum(!vapply(done, isTRUE, logical(1))), "failed\n")
