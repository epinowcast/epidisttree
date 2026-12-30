# Fits every tool to one simulated line list after another, on one core, and
# saves one summary per fit under `$CC_OUT/fits` (default `results/fits`), and
# the imputed onsets of the people with no recorded onset under
# `$CC_OUT/onsets`, and the sampling of each Stan chain under
# `$CC_OUT/chains`. With `CC_TIME_DEFAULT`, the fits of the default model that
# only time the latent one go to `$CC_OUT/timing`. CmdStan writes the draws of each chain straight to
# `$CC_OUT/csv`, in a folder per fit, so the chains that finished are kept if
# the fit is stopped. Fits already saved are skipped, so an interrupted run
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
chain_dir <- file.path(out_dir, "chains")
dir.create(chain_dir, showWarnings = FALSE, recursive = TRUE)
csv_dir <- file.path(out_dir, "csv")
timing_dir <- file.path(out_dir, "timing")
dir.create(timing_dir, showWarnings = FALSE, recursive = TRUE)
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

# The times in seconds of each chain, and the step size, leapfrog steps, tree
# depth and divergences of its sampling draws. Warm-up draws are not saved.
summarise_chains <- function(fit) {
  times <- rstan::get_elapsed_time(fit$fit)
  chains <- nuts_params(fit) |>
    pivot_wider(names_from = Parameter, values_from = Value) |>
    group_by(chain = Chain) |>
    summarise(
      step_size = first(stepsize__),
      leapfrogs = sum(n_leapfrog__),
      mean_depth = mean(treedepth__), max_depth = max(treedepth__),
      divergences = sum(divergent__)
    )
  return(mutate(
    chains,
    warmup_seconds = times[, "warmup"], sampling_seconds = times[, "sample"],
    .after = chain
  ))
}

delay_names <- design$true_delays$delay
truth <- c(
  setNames(design$true_delays$mean, paste0("mean_", delay_names)),
  setNames(design$true_delays$sd, paste0("sd_", delay_names)),
  perror = design$perror
)

# The model data of a line list, for epidisttree's default or latent model. It
# is told the first day a date can take, as chronofix is.
prepare_data <- function(observed, obs_date, latent) {
  prepare <- if (latent) as_epidist_tree_latent_model else as_epidist_tree_model
  return(prepare(
    observed, delays,
    obs_date = obs_date, date_min = design$start, id = "id"
  ))
}

# The formula of both epidisttree models. The onset curve is the package's
# default, written out so that a rerun keeps it if the default changes.
study_formula <- function() {
  return(bf(mu ~ 1, lroot ~ s(root_day, k = 8, fx = TRUE)))
}

# epidisttree's default model, or its latent model with the same
# sampler settings. brms names the Stan file after a hash of its
# code, so fits whose code is the same share one compiled model. CmdStan
# writes its output to `output_dir`, or to a temporary folder if it is `NULL`.
fit_epidisttree <- function(model_data, seed, chains = design$edt_chains,
                            iter = design$edt_iter, output_dir = NULL,
                            ...) {
  return(epidist(
    model_data,
    formula = study_formula(), family = stats::Gamma(link = "log"),
    backend = "cmdstanr", chains = chains, cores = 1, iter = iter,
    seed = seed, refresh = 0, silent = 1, output_dir = output_dir,
    ...
  ))
}

summarise_epidisttree <- function(fit, model_data, sim) {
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
  out <- summarise_draws_by(draws[names(truth)], truth, design$edt_chains)
  attr(out, "seconds") <- sum(rowSums(rstan::get_elapsed_time(fit$fit)))
  attr(out, "chains") <- summarise_chains(fit)
  attr(out, "divergences") <- sum(attr(out, "chains")$divergences)
  # The fit holds the distinct patterns of dates, and the model data has a row
  # and the `id` of each person.
  missing <- sim$observed$id[is.na(sim$observed$onset)]
  onsets <- epidisttree_date_draws(
    fit, model_data,
    ndraws = design$onset_draws
  ) |>
    filter(event == "onset", id %in% missing)
  stopifnot(all(is.na(onsets$recorded)))
  id <- unique(onsets$id)
  draws <- matrix(NA_real_, length(id), max(table(onsets$id)))
  for (i in seq_along(id)) {
    draws[i, ] <- as.numeric(onsets$date[onsets$id == id[i]])
  }
  attr(out, "onsets") <- summarise_onsets(draws, as.integer(id), sim$true)
  return(out)
}

# chronofix with the settings of the Ebola article and the range of dates of
# `chronofix_date_range()`, on one core.
fit_chronofix <- function(sim, seed, setting) {
  cf_data <- sim$observed |>
    transmute(id, group = "all", across(all_of(design$events), as.character)) |>
    chronofix::chronofix_prepare_data(id = "id")
  delay_map <- data.frame(
    from = c("onset", "onset", "hosp"), to = c("report", "hosp", "death"),
    group = "all", distribution = "gamma"
  )
  control <- do.call(chronofix::chronofix_mcmc_control, c(
    list(
      n_steps = design$cf_steps, burnin = design$cf_burnin,
      thinning_factor = design$cf_thin,
      n_chains = design$cf_chains, parallel = FALSE
    ),
    chronofix_date_range(sim$observed, setting)
  ))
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
check_package_defaults <- function(model_data, latent) {
  family <- epidist_family(model_data, family = stats::Gamma(link = "log"))
  formula <- epidist_formula(model_data, family, study_formula())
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
# picked of each setting, as the settings can have different code. The trees
# are kept shallow, as the first iterations of the latent model are otherwise
# slow enough to pass the time limit of the install job.
compile_models <- function() {
  picked <- distinct(selected_runs(), setting, .keep_all = TRUE)
  for (run in split(picked, picked$row)) {
    sim <- simulate_run(run)$observed
    obs_date <- setting_obs_date(run$setting)
    compiled <- union(
      setdiff(tools, "chronofix"), if (time_default) "epidisttree"
    )
    for (tool in compiled) {
      latent <- tool == "latent"
      model_data <- prepare_data(sim, obs_date, latent)
      check_package_defaults(model_data, latent)
      started <- Sys.time()
      fit_epidisttree(
        model_data,
        seed = 1, chains = 1, iter = 20, control = list(max_treedepth = 1)
      )
      cat(
        "compiled the", tool, run$setting, "model in",
        format(Sys.time() - started), "\n"
      )
    }
  }
}

# Saves under a temporary name first, so a job stopped while it writes leaves
# no broken file.
save_result <- function(x, dir, name) {
  part <- file.path(dir, paste0(name, ".part"))
  saveRDS(x, part)
  file.rename(part, file.path(dir, paste0(name, ".rds")))
}

# Names this R process, so that `summarise.R` only pairs the times of fits that
# ran one after the other.
process <- paste(
  Sys.info()[["nodename"]], Sys.getpid(), format(Sys.time(), "%Y%m%d%H%M%S")
)

# Fits one tool to one line list and saves the summary. Returns whether it
# worked.
run_fit <- function(tool, run, sim, name) {
  res <- tryCatch(
    if (tool == "chronofix") {
      fit_chronofix(sim, run$seed, run$setting)
    } else {
      model_data <- prepare_data(
        sim$observed, setting_obs_date(run$setting),
        latent = tool == "latent"
      )
      fit_csv_dir <- file.path(csv_dir, name)
      dir.create(fit_csv_dir, showWarnings = FALSE, recursive = TRUE)
      fit_epidisttree(model_data, run$seed, output_dir = fit_csv_dir) |>
        summarise_epidisttree(model_data, sim)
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
      n_rows = nrow(sim$observed), process = process,
      seconds = attr(res, "seconds"), divergences = attr(res, "divergences")
    )
  onsets <- mutate(
    attr(res, "onsets"),
    tool = tool, setting = run$setting, size = run$size, rep = run$rep
  )
  save_result(onsets, onset_dir, name)
  if (tool != "chronofix") {
    chains <- mutate(
      attr(res, "chains"),
      tool = tool, setting = run$setting, size = run$size, rep = run$rep
    )
    save_result(chains, chain_dir, name)
  }
  save_result(out, fit_dir, name)
  cat("done", name, round(attr(res, "seconds")), "s\n")
  return(TRUE)
}

# Fits the default model to the line list of a latent fit and saves its times.
# `when` is before or after the latent fit. It has the seed of the study's own
# default fit, so its draws are the same and only its times are used.
time_default_fit <- function(when, run, sim) {
  name <- paste0(when, "-", fit_name("latent", run))
  worked <- tryCatch(
    {
      model_data <- prepare_data(
        sim$observed, setting_obs_date(run$setting),
        latent = FALSE
      )
      res <- fit_epidisttree(model_data, run$seed) |>
        summarise_epidisttree(model_data, sim)
      out <- mutate(
        attr(res, "chains"),
        when = when, setting = run$setting, size = run$size, rep = run$rep,
        min_ess = min(res$ess), .before = 1
      )
      save_result(out, timing_dir, name)
      TRUE
    },
    error = \(e) {
      cat("FAILED", name, conditionMessage(e), "\n")
      FALSE
    }
  )
  if (worked) cat("done", name, "\n")
  return(worked)
}

# Fits the tools that have no saved fit to one row of `runs`.
run_row <- function(run) {
  names <- fit_name(tools, run)
  todo <- !file.exists(file.path(fit_dir, paste0(names, ".rds")))
  cat("row", run$row, ":", sum(todo), "fits to run\n")
  if (!any(todo)) {
    return(TRUE)
  }
  sim <- simulate_run(run)
  return(all(map2_lgl(tools[todo], names[todo], \(tool, name) {
    if (tool != "latent" || !time_default) {
      return(run_fit(tool, run, sim, name))
    }
    before <- time_default_fit("before", run, sim)
    fitted <- run_fit(tool, run, sim, name)
    return(before && fitted && time_default_fit("after", run, sim))
  })))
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
