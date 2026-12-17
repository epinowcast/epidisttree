skip_on_cran()
skip_if_no_cmdstan()

skip_if_not_installed("callr")

# The log density and its gradient of the unthreaded and threaded models, at
# a few draws of the threaded one. The model methods are loaded in new R
# sessions, as loading them into one that has loaded rstan, as any brms fit
# does, segfaults on Linux. Each model compiles in its own session at the
# same time, which takes half the time of one after the other. The models are
# built without optimisation, which a log density at a few points does not
# need.
density_pair <- function(code_u, code_t, sdata_u, sdata_t) {
  fit_model <- function(code, sdata, threads, path) {
    cmdstanr::set_cmdstan_path(path)
    model_dir <- tempfile("cd-model-")
    dir.create(model_dir)
    mod <- cmdstanr::cmdstan_model(
      cmdstanr::write_stan_file(code, dir = model_dir),
      compile_model_methods = TRUE, force_recompile = TRUE, quiet = TRUE,
      cpp_options = c(list(O = 0), if (threads) list(stan_threads = TRUE))
    )
    sargs <- list(
      data = sdata, chains = 1, iter_warmup = 20, iter_sampling = 5,
      refresh = 0, seed = 1, show_messages = FALSE
    )
    # One thread still splits the rows into slices of the grain size.
    if (threads) sargs$threads_per_chain <- 1
    fit <- suppressWarnings(do.call(mod$sample, sargs))
    assign("fit", fit, envir = globalenv())
    return(TRUE)
  }
  at_draws <- function(upars) {
    return(lapply(upars, function(u) {
      return(list(lp = fit$log_prob(u), grad = fit$grad_log_prob(u)))
    }))
  }
  # The functions run in other sessions, so take them out of this frame.
  environment(fit_model) <- globalenv()
  environment(at_draws) <- globalenv()
  sessions <- list(callr::r_session$new(), callr::r_session$new())
  on.exit(lapply(sessions, function(x) x$close()), add = TRUE)
  path <- cmdstanr::cmdstan_path()
  sessions[[1]]$call(fit_model, list(code_u, sdata_u, FALSE, path))
  sessions[[2]]$call(fit_model, list(code_t, sdata_t, TRUE, path))
  for (x in sessions) {
    x$poll_process(-1)
    res <- x$read()
    if (!is.null(res$error)) {
      stop(
        "Compiling or fitting a model in a background session failed: ",
        conditionMessage(res$error),
        call. = FALSE
      )
    }
  }
  # Draws of the threaded model, the one whose log density is of interest.
  upars <- sessions[[2]]$run(function() {
    m <- fit$unconstrain_draws(format = "draws_matrix")
    return(lapply(seq_len(nrow(m)), function(j) as.numeric(m[j, ])))
  })
  lp_t <- sessions[[2]]$run(function() as.numeric(fit$draws("lp__")))
  res_u <- sessions[[1]]$run(at_draws, list(upars))
  res_t <- sessions[[2]]$run(at_draws, list(upars))
  out <- lapply(seq_along(upars), function(j) {
    return(list(
      lp = c(res_u[[j]]$lp, res_t[[j]]$lp),
      grad = cbind(res_u[[j]]$grad, res_t[[j]]$grad)
    ))
  })
  return(list(lp_t = lp_t, at = out))
}

# The threaded and unthreaded models agree in log density and gradient.
expect_same_density <- function(data, form) {
  build <- function(fn, threads = NULL) {
    return(suppressMessages(epidist::epidist(
      data,
      formula = form, family = brms::lognormal(), fn = fn,
      threads = threads
    )))
  }
  # A small grain size gives many slices.
  thr <- brms::threading(2, grainsize = 3)
  out <- density_pair(
    build(brms::make_stancode), build(brms::make_stancode, thr),
    unclass(build(brms::make_standata)),
    unclass(build(brms::make_standata, thr))
  )
  expect_true(all(is.finite(out$lp_t)))
  for (at in out$at) {
    expect_lt(abs(diff(at$lp)), 1e-10)
    expect_lt(max(abs(at$grad[, 2] - at$grad[, 1])), 1e-8)
  }
  return(invisible(build(brms::make_standata)))
}

test_that("a threaded fit matches the unthreaded log density", {
  withr::local_seed(1)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    40, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    obs_date = as.Date("2025-02-20")
  )
  obs <- sim$observed
  # Several strata, so slices cut across them.
  obs$grp <- rep_len(c("a", "b", "c"), nrow(obs))
  # Per-row observation times, so rows differ in their normaliser.
  last <- do.call(pmax, c(obs[c("onset", "report", "hosp")], na.rm = TRUE))
  obs$obs <- pmax(last, as.Date("2025-02-10"))
  # Duplicate rows, so some aggregated rows have weights above one.
  obs <- rbind(obs, obs[1:10, ])
  data <- suppressMessages(as_epidist_tree_model(
    obs, delays,
    obs_date = "obs", max_delay = 15, primary = "uniform"
  ))
  sdata <- expect_same_density(
    data, brms::bf(mu ~ grp, perror ~ grp, pmiss ~ grp)
  )
  expect_true(any(sdata$vreal1 > 1))
})

test_that("a threaded fit with a root curve matches the unthreaded one", {
  withr::local_seed(2)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    30, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-10"),
    obs_date = as.Date("2025-02-10")
  )
  data <- suppressMessages(as_epidist_tree_model(
    sim$observed, delays,
    obs_date = as.Date("2025-02-10"), max_delay = 15, primary = "curve",
    date_min = as.Date("2025-01-01")
  ))
  # The rows holding the curve's window fall in several slices.
  expect_same_density(
    data, brms::bf(mu ~ 1, lroot ~ s(root_day, k = 5))
  )
})

test_that("a threaded fit with open pathways matches the unthreaded one", {
  withr::local_seed(3)
  delays <- epidisttree_delays(
    from = c("onset", "hosp", "hosp"), to = c("hosp", "death", "discharge"),
    pathway = list(c("alive", "dead"), "dead", "alive"),
    name = c("hosp", "death", "discharge")
  )
  end <- as.Date("2025-03-01")
  sim <- simulate_epidisttree(
    40, delays,
    mean = c(4, 6, 10), sd = c(2, 3, 4),
    pathway_probs = c(alive = 0.6, dead = 0.4),
    start = as.Date("2025-01-01"), end = end, obs_date = end
  )
  obs <- sim$observed
  # The pathway is known only once the outcome is recorded.
  obs$pathway <- NA_character_
  obs$pathway[!is.na(obs$death)] <- "dead"
  obs$pathway[!is.na(obs$discharge)] <- "alive"
  obs$grp <- rep_len(c("a", "b"), nrow(obs))
  data <- suppressMessages(as_epidist_tree_model(
    obs, delays,
    pathway = "pathway", obs_date = end, max_delay = 15,
    primary = "uniform"
  ))
  expect_true(attr(data, "edt_open"))
  expect_same_density(data, brms::bf(mu ~ grp, ppathdead ~ grp))
})
