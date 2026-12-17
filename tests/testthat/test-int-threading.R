skip_on_cran()
skip_if_no_cmdstan()

skip_if_not_installed("callr")

# The log density and its gradient of the unthreaded and threaded models, at
# a few draws of the unthreaded one. The model methods are loaded in a new R
# session, as loading them into one that has loaded rstan, as any brms fit
# does, segfaults on Linux.
density_pair <- function(code_u, code_t, sdata_u, sdata_t) {
  return(callr::r(
    function(code_u, code_t, sdata_u, sdata_t, path) {
      cmdstanr::set_cmdstan_path(path)
      compile <- function(code, threads) {
        model_dir <- tempfile("cd-model-")
        dir.create(model_dir)
        return(cmdstanr::cmdstan_model(
          cmdstanr::write_stan_file(code, dir = model_dir),
          compile_model_methods = TRUE, force_recompile = TRUE, quiet = TRUE,
          cpp_options = c(
            # A log density at a few points does not need optimised code,
            # which takes a quarter longer to build.
            list(O = 0), if (threads) list(stan_threads = TRUE)
          )
        ))
      }
      run <- function(mod, sdata, threads) {
        sargs <- list(
          data = sdata, chains = 1, iter_warmup = 20, iter_sampling = 5,
          refresh = 0, seed = 1, show_messages = FALSE
        )
        # One thread still splits the rows into slices of the grain size.
        if (threads) sargs$threads_per_chain <- 1
        return(suppressWarnings(do.call(mod$sample, sargs)))
      }
      fit_u <- run(compile(code_u, FALSE), sdata_u, FALSE)
      fit_t <- run(compile(code_t, TRUE), sdata_t, TRUE)
      upars <- fit_u$unconstrain_draws(format = "draws_matrix")
      out <- lapply(seq_len(nrow(upars)), function(j) {
        u <- as.numeric(upars[j, ])
        return(list(
          lp = c(fit_u$log_prob(u), fit_t$log_prob(u)),
          grad = cbind(fit_u$grad_log_prob(u), fit_t$grad_log_prob(u))
        ))
      })
      return(list(lp_t = as.numeric(fit_t$draws("lp__")), at = out))
    },
    args = list(
      code_u = code_u, code_t = code_t, sdata_u = sdata_u, sdata_t = sdata_t,
      path = cmdstanr::cmdstan_path()
    )
  ))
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
