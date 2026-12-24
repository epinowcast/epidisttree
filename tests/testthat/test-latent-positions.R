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
  out <- suppressWarnings(system2(model$exe_file(), c(
    "log_prob", paste0("constrained_params=", shQuote(files[2])), "jacobian=0",
    "data", paste0("file=", shQuote(files[1])),
    "output", paste0("file=", shQuote(files[3])), "sig_figs=16"
  ), stdout = TRUE, stderr = TRUE))
  # `system2()` gives a status only when the program fails.
  if (!is.null(attr(out, "status"))) {
    stop(paste(out, collapse = "\n"), call. = FALSE)
  }
  return(utils::read.csv(files[3], comment.char = "#")[["lp__"]])
}

# The same program with the positions themselves as parameters.
plain_program <- function(code) {
  swap <- c(
    "matrix<multiplier=sqrt(edt_Nu)>[edt_Nu, edt_E] edt_zu;" =
      "matrix<lower=0, upper=1>[edt_Nu, edt_E] edt_zu;",
    "matrix<multiplier=sqrt(edt_Nu)>[edt_Nu, edt_E] edt_zw;" =
      "matrix<lower=0, upper=1>[edt_Nu, edt_E] edt_zw;",
    "inv_logit(edt_zu)" = "edt_zu",
    "inv_logit(edt_zw)" = "edt_zw",
    "target += logistic_lpdf(to_vector(edt_zu) | 0, 1);" = "",
    "target += logistic_lpdf(to_vector(edt_zw) | 0, 1);" = ""
  )
  for (from in names(swap)) {
    expect_match(code, from, fixed = TRUE)
    code <- sub(from, swap[[from]], code, fixed = TRUE)
  }
  return(code)
}

# The log density of the model is that of the positions, with a flat prior,
# and the Jacobian of the logit.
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
  # A value for each term of the root curve, however many it has.
  if (!is.null(sdata$Ks_lroot)) {
    pars$bs_lroot <- as.array(rep_len(c(1, 0.3, -0.2), sdata$Ks_lroot))
  }
  dims <- c(sdata$edt_Nu, sdata$edt_E)
  near_middle <- function(seed) {
    return(withr::with_seed(
      seed, matrix(stats::runif(prod(dims), 0.3, 0.7), dims[1])
    ))
  }
  u <- near_middle(1)
  w <- near_middle(2)
  model <- stan_log_prob(code, sdata, c(pars, list(
    edt_zu = stats::qlogis(u), edt_zw = stats::qlogis(w)
  )))
  plain <- stan_log_prob(
    plain_program(code), sdata, c(pars, list(edt_zu = u, edt_zw = w))
  )
  jacobian <- sum(log(u * (1 - u))) + sum(log(w * (1 - w)))
  expect_true(is.finite(plain))
  expect_equal(model, plain + jacobian, tolerance = 1e-10)
  return(invisible())
}

test_that("sampling the logit of the positions leaves their density as it is", {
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
      Intercept_errorthetalaplace = 0.2
    )
  )
})

test_that("the density of the positions holds with unknown pathways", {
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

test_that("results of a fit do not depend on the saved positions", {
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
  # The same fit with other values of the positions.
  other <- fit
  samples <- other$fit@sim$samples[[1]]
  saved <- grepl("^edt_z[uw]\\[", names(samples))
  expect_identical(sum(saved), 2L * 3L * sum(fit$data$n > 0))
  samples[saved] <- lapply(samples[saved], function(x) 5 - 2 * x)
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
  expect_false(any(grepl("edt_z", printed, fixed = TRUE)))
})
