# Fits every tool to one simulated line list after another, on one core, and
# saves one summary per fit under `$CC_OUT/fits` (default `results/fits`), and
# the imputed onsets of the people with no recorded onset under
# `$CC_OUT/onsets`. Fits already saved are skipped, so an interrupted run
# resumes where it stopped.
#
#   Rscript fit.R          every row of `runs` picked by the `CC_*` variables
#   Rscript fit.R 31       row 31 of `runs`, as a task of the Slurm array does
#   Rscript fit.R compile  only compile the Stan models
#
# `design.R` has the table of runs and the `CC_*` variables. The compiled
# models are kept in `CC_MODELS` (default `$CC_OUT/models`), so that every
# process shares them.
args <- commandArgs(FALSE)
here <- dirname(sub("^--file=", "", args[grepl("^--file=", args)][1]))
source(file.path(here, "design.R"))
library(epidisttree)
library(epidist)
library(brms)
library(posterior)

out_dir <- Sys.getenv("CC_OUT", unset = file.path(here, "results"))
fit_dir <- file.path(out_dir, "fits")
onset_dir <- file.path(out_dir, "onsets")
dir.create(fit_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(onset_dir, showWarnings = FALSE, recursive = TRUE)
# brms writes its Stan files here, named by a hash of their code, and cmdstanr
# compiles beside them. It writes nothing if the compiled model is there.
model_dir <- Sys.getenv("CC_MODELS", unset = file.path(out_dir, "models"))
dir.create(model_dir, showWarnings = FALSE, recursive = TRUE)
options(cmdstanr_write_stan_file_dir = model_dir)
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

# The imputed onset of each person with no recorded onset, against the true
# one. `draws` is a matrix with a row per person in `id` and a column per
# draw, as whole days since 1970-01-01.
summarise_onsets <- function(draws, id, true) {
  bounds <- c((1 - design$interval) / 2, (1 + design$interval) / 2)
  q <- apply(draws, 1, quantile, c(bounds, 0.5), names = FALSE)
  return(tibble(
    id = id, truth = as.numeric(true$onset)[match(id, true$id)],
    mean = rowMeans(draws), median = q[3, ], lower = q[1, ], upper = q[2, ]
  ))
}

delay_names <- design$true_delays$delay
truth <- c(
  setNames(design$true_delays$mean, paste0("mean_", delay_names)),
  setNames(design$true_delays$sd, paste0("sd_", delay_names)),
  perror = design$perror
)

# epidisttree with its defaults, or its latent model with the same
# sampler settings. brms names the Stan file after a hash of its
# code, so fits whose code is the same share one compiled model.
fit_epidisttree <- function(sim, seed, obs_date, latent = FALSE,
                            chains = design$edt_chains,
                            iter = design$edt_iter) {
  prepare <- if (latent) as_epidist_tree_latent_model else as_epidist_tree_model
  model_data <- prepare(sim, delays, obs_date = obs_date, id = "id")
  return(epidist(
    model_data,
    formula = bf(mu ~ 1), family = stats::Gamma(link = "log"),
    backend = "cmdstanr", chains = chains, cores = 1, iter = iter,
    seed = seed, refresh = 0, silent = 1
  ))
}

summarise_epidisttree <- function(fit, sim) {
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
  onsets <- epidisttree_date_draws(fit, ndraws = design$onset_draws) |>
    filter(event == "onset", id %in% sim$observed$id[is.na(sim$observed$onset)])
  id <- unique(onsets$id)
  draws <- matrix(NA_real_, length(id), max(table(onsets$id)))
  for (i in seq_along(id)) {
    draws[i, ] <- as.numeric(onsets$date[onsets$id == id[i]])
  }
  attr(out, "onsets") <- summarise_onsets(draws, as.integer(id), sim$true)
  return(out)
}

# chronofix with the settings of the Ebola article, on one core.
fit_chronofix <- function(sim, seed) {
  cf_data <- sim$observed |>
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
  missing <- which(is.na(sim$observed$onset))
  # Its dates are times, so the day is the floor.
  dates <- floor(fit$augmented_data$estimated_dates[, "onset", ])
  id <- as.integer(rownames(dates))
  out_rows <- id %in% missing
  attr(out, "onsets") <- summarise_onsets(
    dates[out_rows, , drop = FALSE], id[out_rows], sim$true
  )
  return(out)
}

# The arms must fit through `epidist()`, so that the package's defaults
# (metric, adapt_delta where it sets one, and the starting values) are the
# ones measured. This checks that `epidist_fit_args()` sets the metric and
# the starting values.
check_package_defaults <- function(sim, latent, obs_date) {
  prepare <- if (latent) as_epidist_tree_latent_model else as_epidist_tree_model
  model_data <- prepare(sim, delays, obs_date = obs_date, id = "id")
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

# Compiles the model of each tool with a short fit to the first line list
# picked of each setting, as the settings can have different code.
compile_models <- function() {
  picked <- distinct(selected_runs(), setting, .keep_all = TRUE)
  for (run in split(picked, picked$row)) {
    sim <- simulate_run(run)$observed
    obs_date <- setting_obs_date(run$setting)
    for (tool in setdiff(tools, "chronofix")) {
      latent <- tool == "latent"
      check_package_defaults(sim, latent, obs_date)
      started <- Sys.time()
      fit_epidisttree(sim, 1, obs_date, latent, chains = 1, iter = 100)
      cat(
        "compiled the", tool, run$setting, "model in",
        format(Sys.time() - started), "\n"
      )
    }
  }
}

# Fits one tool to one line list and saves the summary. Returns whether it
# worked.
run_fit <- function(tool, run, sim, name) {
  res <- tryCatch(
    if (tool == "chronofix") {
      fit_chronofix(sim, run$seed)
    } else {
      fit_epidisttree(
        sim$observed, run$seed, setting_obs_date(run$setting),
        latent = tool == "latent"
      ) |>
        summarise_epidisttree(sim)
    },
    error = \(e) e
  )
  if (inherits(res, "error")) {
    cat("FAILED", name, conditionMessage(res), "\n")
    return(FALSE)
  }
  out <- res |>
    mutate(
      tool = tool, setting = run$setting, size = run$size, rep = run$rep,
      n_rows = nrow(sim$observed),
      seconds = attr(res, "seconds"), divergences = attr(res, "divergences")
    )
  onsets <- mutate(
    attr(res, "onsets"),
    tool = tool, setting = run$setting, size = run$size, rep = run$rep
  )
  saveRDS(onsets, file.path(onset_dir, name))
  saveRDS(out, file.path(fit_dir, name))
  cat("done", name, round(attr(res, "seconds")), "s\n")
  return(TRUE)
}

# Fits the tools that have no saved fit to one row of `runs`.
run_row <- function(run) {
  # The names of the flat fits have no setting.
  setting <- if (run$setting == "flat") "" else paste0(run$setting, "-")
  names <- sprintf("%s-%s%d-%02d.rds", tools, setting, run$size, run$rep)
  todo <- !file.exists(file.path(fit_dir, names))
  cat("row", run$row, ":", sum(todo), "fits to run\n")
  if (!any(todo)) {
    return(TRUE)
  }
  sim <- simulate_run(run)
  return(all(map2_lgl(
    tools[todo], names[todo],
    \(tool, name) run_fit(tool, run, sim, name)
  )))
}

task <- commandArgs(TRUE)
if (identical(task, "compile")) {
  compile_models()
} else {
  picked <- if (length(task) > 0) {
    filter(runs, row %in% as.integer(task))
  } else {
    selected_runs()
  }
  stopifnot(nrow(picked) > 0)
  worked <- map_lgl(split(picked, picked$row), run_row)
  if (!all(worked)) quit(status = 1)
}
