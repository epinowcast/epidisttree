skip_on_cran()
skip_if_no_cmdstan()

skip_if_not_installed("callr")

# The log density and gradient at `a` of a model that sums terms which are
# all -Inf with one that is finite. The model methods are loaded in a new R
# session, as in the int-threading tests.
impossible_density <- function(body, a) {
  dat <- suppressMessages(as_epidist_tree_model(
    data.frame(
      onset = as.Date("2025-01-01"), report = as.Date("2025-01-02"),
      hosp = as.Date(NA), death = as.Date(NA)
    ),
    toy_structure()$delays,
    obs_date = as.Date("2025-01-02"), max_delay = 6L, primary = "uniform"
  ))
  code <- paste(
    edt_functions_code(dat),
    "parameters { real<lower=0, upper=1> a; }",
    "model {", body, "}",
    sep = "\n"
  )
  return(callr::r(
    function(code, a, path, cargs) {
      cmdstanr::set_cmdstan_path(path)
      mod <- do.call(cmdstanr::cmdstan_model, c(
        list(cmdstanr::write_stan_file(code)), cargs,
        list(force_recompile = TRUE, quiet = TRUE)
      ))
      suppressWarnings(mod$sample(
        data = list(), chains = 1, iter_warmup = 5, iter_sampling = 1,
        refresh = 0, seed = 1, show_messages = FALSE, init = 0.5
      )) -> fit
      u <- fit$unconstrain_draws(format = "draws_matrix")[1, ] * 0 + a
      return(list(
        lp = fit$log_prob(as.numeric(u)),
        grad = fit$grad_log_prob(as.numeric(u))
      ))
    },
    args = list(
      code = code, a = a, path = cmdstanr::cmdstan_path(),
      cargs = cmdstan_compile_args(TRUE)
    )
  ))
}

test_that("terms that are all impossible keep the gradient finite", {
  # A bare log_sum_exp() of -Inf terms has a NaN gradient.
  body <- "
    vector[2] x = rep_vector(negative_infinity(), 2);
    x[1] += 0 * a;
    target += log_sum_exp(epidisttree_log_sum_exp(x), log(a));
    target += log_sum_exp(epidisttree_log(0 * a), log(a));
  "
  out <- impossible_density(body, qlogis(0.3))
  expect_true(is.finite(out$lp))
  expect_true(all(is.finite(out$grad)))
})

test_that("a fit starts and samples with a tight delay and no row errors", {
  # With `perror` fixed at 0 a record far in a delay's tail has no error term
  # to fall back on, so every initial value must still give a finite density.
  withr::local_seed(1)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    40, delays,
    mean = c(25, 5), sd = c(1, 3), perror = 0,
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    obs_date = as.Date("2025-02-20")
  )
  dat <- suppressMessages(as_epidist_tree_model(
    sim$observed, delays,
    obs_date = as.Date("2025-02-20"), max_delay = 60, primary = "uniform"
  ))
  fit <- suppressWarnings(suppressMessages(epidist::epidist(
    dat,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    prior = brms::prior_string(
      "constant(-800)",
      class = "Intercept", dpar = "perror"
    ),
    backend = "cmdstanr", chains = 1, iter = 100, warmup = 50, refresh = 0,
    seed = 1
  )))
  expect_true(all(is.finite(brms::log_lik(fit))))
  expect_true(all(is.finite(brms::log_posterior(fit)$Value)))
})

test_that("a record far in a delay tail keeps a fit finite", {
  withr::local_seed(2)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    40, delays,
    mean = c(4, 5), sd = c(0.5, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    obs_date = as.Date("2025-02-20")
  )
  obs <- sim$observed
  # A report 40 days after onset, far beyond a delay with mean 4 and sd 0.5.
  first <- which.min(obs$onset)
  obs$report[first] <- obs$onset[first] + 40
  dat <- suppressMessages(as_epidist_tree_model(
    obs, delays,
    obs_date = as.Date("2025-02-20"), max_delay = 60, primary = "uniform"
  ))
  fit <- suppressWarnings(suppressMessages(epidist::epidist(
    dat,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    backend = "cmdstanr", chains = 1, iter = 100, warmup = 50, refresh = 0,
    seed = 1
  )))
  expect_true(all(is.finite(brms::log_posterior(fit)$Value)))
  expect_true(all(is.finite(brms::log_lik(fit))))
})
