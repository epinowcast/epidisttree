skip_on_cran()
skip_if_no_cmdstan()

# The log density CmdStan gives a program at one set of parameters, without
# the Jacobians Stan adds for the bounds of the parameters.
stan_log_prob <- function(code, sdata, pars) {
  model <- cmdstanr::cmdstan_model(cmdstanr::write_stan_file(code))
  files <- file.path(
    withr::local_tempdir(), c("data.json", "pars.json", "out.csv")
  )
  cmdstanr::write_stan_json(sdata, files[1])
  cmdstanr::write_stan_json(pars, files[2])
  run <- processx::run(model$exe_file(), c(
    "log_prob", paste0("constrained_params=", files[2]), "jacobian=0",
    "data", paste0("file=", files[1]), "output", paste0("file=", files[3]),
    "sig_figs=16"
  ), error_on_status = FALSE)
  if (run$status != 0) stop(run$stdout, run$stderr)
  return(utils::read.csv(files[3], comment.char = "#")[["lp__"]])
}

# The same program with the positions themselves as parameters.
unscaled_program <- function(code) {
  swap <- c(
    "matrix[edt_Nu, edt_E] edt_u_raw;" =
      "matrix<lower=0, upper=1>[edt_Nu, edt_E] edt_u;",
    "matrix[edt_Nu, edt_E] edt_w_raw;" =
      "matrix<lower=0, upper=1>[edt_Nu, edt_E] edt_w;"
  )
  for (from in names(swap)) {
    expect_match(code, from, fixed = TRUE)
    code <- sub(from, swap[[from]], code, fixed = TRUE)
  }
  scaling <- .edt_latent_transform()
  expect_match(code, scaling, fixed = TRUE)
  return(sub(scaling, "", code, fixed = TRUE))
}

# The gap between the log density of the model and that of the program
# without the scale, less the Jacobian of the transform.
expect_same_density <- function(data, formula, family, pars) {
  build <- function(fn) {
    return(suppressWarnings(suppressMessages(epidist::epidist(
      data,
      formula = formula, family = family, fn = fn
    ))))
  }
  code <- as.character(build(brms::make_stancode))
  sdata <- unclass(build(brms::make_standata))
  attributes(sdata) <- attributes(sdata)["names"]
  dims <- c(sdata$edt_Nu, sdata$edt_E)
  # Positions near where the package starts them, so each has a density.
  u <- .edt_latent_init_u(suppressMessages(transformed_rows(
    data, formula, family
  )))
  w <- withr::with_seed(1, matrix(stats::runif(prod(dims), 0.3, 0.7), dims[1]))
  u <- u + withr::with_seed(2, matrix(
    stats::runif(prod(dims), -0.05, 0.05), dims[1]
  ))
  scaled <- stan_log_prob(code, sdata, c(pars, list(
    edt_u_raw = .edt_latent_scaled(u), edt_w_raw = .edt_latent_scaled(w)
  )))
  plain <- stan_log_prob(
    unscaled_program(code), sdata, c(pars, list(edt_u = u, edt_w = w))
  )
  jacobian <- sum(log(u * (1 - u))) + sum(log(w * (1 - w)))
  expect_true(is.finite(plain))
  expect_equal(scaled, plain + jacobian, tolerance = 1e-10)
  return(invisible())
}

transformed_rows <- function(data, formula, family) {
  fam <- epidist::epidist_family(data, family = family)
  form <- epidist::epidist_formula(data, fam, formula)
  return(epidist::epidist_transform_data_model(data, fam, form))
}

test_that("scaling the positions changes the density by the Jacobian alone", {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- withr::with_seed(8, simulate_epidisttree(
    30, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-01-30"),
    obs_date = as.Date("2025-02-05"), pmiss = 0.1, perror = 0.05
  ))
  observed <- sim$observed[!is.na(sim$observed$report), ]
  dates <- observed[c("onset", "report", "hosp")]
  observed$contact <- pmax(
    do.call(pmax, c(dates, na.rm = TRUE)), as.Date("2025-02-01")
  )
  data <- suppressWarnings(suppressMessages(as_epidist_tree_latent_model(
    observed, delays,
    obs_date = as.Date("2025-02-05"), entry = "report", max_delay = 15,
    last_contact = "contact", date_min = as.Date("2024-12-25")
  )))
  expect_same_density(
    data, brms::bf(mu ~ 1),
    epidisttree_family(
      stats::Gamma(link = "log"),
      error = c("uniform", "laplace")
    ),
    list(
      Intercept = 1.2, Intercept_shape = 0.8, Intercept_muonsethosp = 1.6,
      Intercept_shapeonsethosp = 1, Intercept_perror = -2,
      Intercept_pmiss = -2, Intercept_errorscale = 1,
      Intercept_errorthetalaplace = 0.2, bs_lroot = array(1, 1),
      zs_lroot_1_1 = c(0.3, -0.2), sds_lroot_1 = array(0.7, 1)
    )
  )
})

test_that("scaling holds with unknown pathways and a flat root", {
  data <- open_sim(30, 5)
  class(data) <- c("epidist_tree_latent_model", class(data))
  attr(data, "quad_nodes") <- 5L
  expect_same_density(
    data, brms::bf(mu ~ 1), brms::lognormal(), list(
      Intercept = 1.2, Intercept_sigma = -0.5, Intercept_mudeath = 1.6,
      Intercept_sigmadeath = -0.6, Intercept_mudischarge = 2.1,
      Intercept_sigmadischarge = -0.7, Intercept_perror = -2,
      Intercept_pmiss = -2, Intercept_ppathdead = -0.4
    )
  )
})

test_that("results of a fit do not depend on the scaled positions", {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- withr::with_seed(8, simulate_epidisttree(
    20, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-01-20"),
    obs_date = as.Date("2025-01-25"), pmiss = 0.2, perror = 0.05
  ))
  data <- suppressMessages(as_epidist_tree_latent_model(
    sim$observed, delays,
    obs_date = as.Date("2025-01-25"), max_delay = 10
  ))
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    backend = "cmdstanr", chains = 1, iter = 60, warmup = 30,
    refresh = 0, seed = 1
  )))
  # The same fit with other values of the scaled positions.
  other <- fit
  samples <- other$fit@sim$samples[[1]]
  scaled <- grepl("^edt_[uw]_raw\\[", names(samples))
  expect_identical(sum(scaled), 2L * 3L * sum(fit$data$n > 0))
  samples[scaled] <- lapply(samples[scaled], function(x) 5 - 2 * x)
  other$fit@sim$samples[[1]] <- samples
  expect_false(identical(
    posterior::as_draws_matrix(other$fit), posterior::as_draws_matrix(fit$fit)
  ))

  log_lik <- brms::log_lik(fit)
  expect_true(all(is.finite(log_lik)))
  expect_identical(brms::log_lik(other), log_lik)
  date_draws <- function(x) {
    return(withr::with_seed(1, epidisttree_date_draws(x, data, ndraws = 10)))
  }
  dates <- date_draws(fit)
  expect_gt(nrow(dates), 0)
  expect_identical(date_draws(other), dates)
  printed <- suppressWarnings(utils::capture.output(print(summary(fit))))
  expect_true(any(grepl("perror_Intercept", printed, fixed = TRUE)))
  expect_false(any(grepl("edt_[uw]_raw", printed)))
})
