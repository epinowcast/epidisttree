# Model data and the family and formula a fit of it uses.
fit_args_setup <- function(formula = brms::bf(mu ~ 1)) {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- withr::with_seed(1, simulate_epidisttree(
    30, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-10"),
    obs_date = as.Date("2025-02-10")
  ))
  sim$observed$grp <- factor(rep_len(1:3, nrow(sim$observed)))
  sim$observed$level <- rep_len(1:4, nrow(sim$observed))
  sim$observed$x <- seq_len(nrow(sim$observed)) / 10
  cd <- suppressMessages(as_epidist_tree_model(
    sim$observed, delays,
    obs_date = as.Date("2025-02-10"), max_delay = 15, primary = "uniform"
  ))
  fam <- epidist::epidist_family(cd, family = brms::lognormal())
  form <- epidist::epidist_formula(cd, fam, formula)
  tdata <- suppressMessages(
    epidist::epidist_transform_data_model(cd, fam, form)
  )
  return(list(data = tdata, family = fam, formula = form, model = cd))
}

test_that("wrong-date and missingness intercepts start at their prior", {
  s <- fit_args_setup(brms::bf(mu ~ 1, pmiss ~ 1, perrorreport ~ 1))
  args <- epidist::epidist_fit_args(
    s$data, list(chains = 3),
    family = s$family, formula = s$formula
  )
  expect_length(args$init, 3)
  for (init in args$init) {
    expect_named(
      init, c("Intercept_perror", "Intercept_pmiss", "Intercept_perrorreport"),
      ignore.order = TRUE
    )
    expect_lt(abs(init$Intercept_perror + 3), 0.5 + 1e-12)
    expect_lt(abs(init$Intercept_pmiss + 2), 0.5 + 1e-12)
    expect_lt(abs(init$Intercept_perrorreport), 0.5 + 1e-12)
  }
  # Chains start at different values.
  expect_false(identical(args$init[[1]], args$init[[2]]))
})

first_model <- function(formula = brms::bf(mu ~ 1), latent = FALSE) {
  model <- fit_args_setup(formula)$model
  if (latent) class(model) <- c("epidist_tree_latent_model", class(model))
  return(model)
}

# The starting values of a first fit, as `brm()` is given them.
first_inits <- function(formula = brms::bf(mu ~ 1), latent = FALSE,
                        family = brms::lognormal(), ...) {
  return(suppressWarnings(suppressMessages(epidist::epidist(
    first_model(formula, latent),
    formula = formula, family = family, chains = 3,
    fn = function(..., init = NULL) list(init = init, chains = 3), ...
  )))$init)
}

test_that("delays start near the medians of the prior in use", {
  user <- brms::set_prior(
    "student_t(3, 2, 10)",
    class = "Intercept", dpar = "muonsethosp"
  )
  for (latent in c(FALSE, TRUE)) {
    init <- first_inits(latent = latent, prior = user)
    at <- function(name) vapply(init, `[[`, numeric(1), name)
    # epidist's priors for the lognormal are normal(1, 1) and
    # normal(-0.7, 0.4). Chains are up to half a standard deviation away.
    expect_equal(at("Intercept"), c(0.5, 1, 1.5), tolerance = 0.02)
    expect_equal(at("Intercept_sigma"), c(-0.9, -0.7, -0.5), tolerance = 0.02)
    # A wide prior spreads them by no more than half a unit.
    expect_equal(at("Intercept_muonsethosp"), c(1.5, 2, 2.5))
    expect_equal(at("Intercept_perror"), c(-3.5, -3, -2.5))
  }
})

test_that("only the delay intercepts a start is known for are given one", {
  prior <- brms::set_prior("constant(0.5)", class = "Intercept") +
    brms::set_prior(
      "gamma(2, 1)",
      class = "Intercept", dpar = "sigmaonsethosp"
    )
  init <- first_inits(brms::bf(mu ~ 1, sigma ~ 0 + grp), prior = prior)
  expect_named(
    init[[1]],
    c("Intercept_perror", "Intercept_pmiss", "Intercept_muonsethosp"),
    ignore.order = TRUE
  )
  expect_identical(first_inits(init = 0), 0)
})

test_that("coefficients of a delay without an intercept start at their prior", {
  prior <- brms::set_prior("normal(2, 1)", class = "b") +
    brms::set_prior("normal(3, 0.4)", class = "b", coef = "grp2") +
    brms::set_prior("normal(-1, 0.4)", class = "b", dpar = "sigma")
  for (latent in c(FALSE, TRUE)) {
    init <- first_inits(
      brms::bf(mu ~ 0 + grp, sigma ~ 0 + grp, muonsethosp ~ 1 + grp),
      latent = latent, prior = prior
    )
    # Each chain is a step of half a standard deviation from the next.
    expect_equal(init[[1]]$b, array(c(1.5, 2.8, 1.5)), tolerance = 0.02)
    expect_equal(init[[2]]$b, array(c(2, 3, 2)), tolerance = 0.02)
    expect_equal(init[[3]]$b, array(c(2.5, 3.2, 2.5)), tolerance = 0.02)
    expect_equal(init[[2]]$b_sigma, array(rep(-1, 3)), tolerance = 0.02)
    # A covariate beside an intercept starts as brms sets it.
    expect_null(init[[1]]$b_muonsethosp)
    expect_false(is.null(init[[1]]$Intercept_muonsethosp))
  }
})

test_that("delays start at their prior when none has an intercept", {
  dpars <- c("", "sigma", "muonsethosp", "sigmaonsethosp")
  prior <- Reduce(`+`, lapply(dpars, function(dpar) {
    return(brms::set_prior("normal(1, 1)", class = "b", dpar = dpar))
  }))
  init <- first_inits(
    brms::bf(
      mu ~ 0 + grp, sigma ~ 0 + grp, muonsethosp ~ 0 + grp,
      sigmaonsethosp ~ 0 + grp
    ),
    prior = prior
  )
  for (name in c("b", paste0("b_", dpars[-1]))) {
    expect_equal(init[[2]][[name]], array(rep(1, 3)), tolerance = 0.02)
  }
  expect_false(any(startsWith(names(init[[1]]), "Intercept_mu")))
})

test_that("coefficients are left to brms when one has no start", {
  by_group <- brms::bf(mu ~ 0 + grp)
  b <- function(...) {
    return(suppressWarnings(first_inits(by_group, ...))[[1]]$b)
  }
  prior <- function(...) brms::set_prior(..., class = "b")
  expect_null(b())
  expect_null(b(prior = prior("normal(2, 1)", coef = "grp1")))
  expect_null(b(
    prior = prior("normal(2, 1)") + prior("gamma(2, 1)", coef = "grp1")
  ))
  expect_null(b(prior = prior("normal(2, 1)", lb = 2)))
  expect_length(b(prior = prior("normal(2, 1)", lb = 0)), 3)
})

test_that("a non-linear delay starts its parameters at their prior", {
  formula <- brms::bf(mu ~ base + shift, nl = TRUE) +
    brms::lf(base ~ 1) + brms::lf(shift ~ 0 + grp)
  prior <- brms::set_prior("normal(2, 1)", nlpar = "base") +
    brms::set_prior("normal(0, 0.2)", nlpar = "shift")
  init <- first_inits(formula, prior = prior)
  expect_equal(init[[1]]$b_base, array(1.5), tolerance = 0.02)
  expect_equal(init[[2]]$b_shift, array(rep(0, 3)), tolerance = 0.02)
  init <- first_inits(
    formula,
    prior = brms::set_prior("normal(2, 1)", nlpar = "base")
  )
  expect_equal(init[[1]]$b_base, array(1.5), tolerance = 0.02)
  expect_null(init[[1]]$b_shift)
  # A parameter of the formula can have a non-linear formula of its own.
  nested <- brms::bf(mu ~ base, nl = TRUE) + brms::nlf(base ~ start + 1) +
    brms::lf(start ~ 1)
  init <- first_inits(
    nested,
    prior = brms::set_prior("normal(2, 1)", nlpar = "start")
  )
  expect_equal(init[[1]]$b_start, array(1.5), tolerance = 0.02)
})

test_that("a centred non-linear parameter starts its own intercept", {
  prior <- brms::set_prior(
    "normal(-1, 0.4)",
    class = "Intercept", nlpar = "a"
  ) +
    brms::set_prior("normal(0, 1)", class = "b", nlpar = "a") +
    brms::set_prior("normal(2, 1)", class = "b")
  centred <- brms::lf(a ~ 1 + x, center = TRUE)
  sigma <- brms::nlf(sigma ~ a)
  init <- first_inits(brms::bf(mu ~ 1) + sigma + centred, prior = prior[1:2, ])
  expect_equal(init[[2]]$Intercept, 1, tolerance = 0.02)
  expect_equal(init[[2]]$Intercept_a, -1, tolerance = 0.02)
  expect_null(init[[2]]$b_a)
  # The intercept of the parameter is not one of `mu`.
  init <- first_inits(brms::bf(mu ~ 0 + grp) + sigma + centred, prior = prior)
  expect_equal(init[[2]]$b, array(rep(2, 3)), tolerance = 0.02)
  expect_null(init[[2]]$Intercept)
  init <- first_inits(
    brms::bf(mu ~ a, nl = TRUE) + centred,
    prior = prior[1:2, ]
  )
  expect_equal(init[[2]]$Intercept_a, -1, tolerance = 0.02)
})

test_that("coefficients of unused levels have a start when they are kept", {
  prior <- brms::set_prior("normal(2, 1)", class = "b")
  model <- first_model(brms::bf(mu ~ 0 + grp))
  model$grp <- factor(model$grp, levels = 1:4)
  b <- function(...) {
    init <- suppressWarnings(suppressMessages(epidist::epidist(
      model,
      formula = brms::bf(mu ~ 0 + grp), family = brms::lognormal(),
      prior = prior, chains = 3, fn = function(..., init = NULL) init, ...
    )))
    return(init[[1]]$b)
  }
  expect_length(b(), 3)
  expect_length(b(drop_unused_levels = FALSE), 4)
})

test_that("a start that the Stan code does not declare is dropped", {
  s <- fit_args_setup()
  start <- function(n) list(median = rep(1, n), spread = rep(0.5, n))
  starts <- list(Intercept = start(1), Intercept_sigma = start(2), b = start(1))
  kept <- .edt_declared_starts(starts, s$data, s$family, s$formula)
  expect_named(kept, "Intercept")
  # The coefficients of a QR decomposition have another name.
  prior <- brms::set_prior("normal(2, 1)", class = "b")
  by_qr <- brms::bf(mu ~ 0 + grp, decomp = "QR")
  expect_null(first_inits(by_qr, prior = prior)[[1]]$b)
})

test_that("a delay prior that R cannot evaluate leaves the start to brms", {
  for (prior in c("normal(logit(0.6), 1)", "normal(log(0), 1)")) {
    init <- first_inits(prior = brms::set_prior(prior, class = "Intercept"))
    expect_null(init[[1]]$Intercept)
    expect_false(is.null(init[[1]]$Intercept_sigma))
  }
})

test_that("delay starts stay within the bounds of the parameter", {
  bounded <- function(...) {
    prior <- brms::set_prior("normal(1, 1)", class = "Intercept", ...)
    return(first_inits(prior = prior)[[1]]$Intercept)
  }
  # The chains would start from 0.5 to 1.5.
  expect_equal(bounded(lb = 0), 0.5, tolerance = 0.02)
  expect_equal(bounded(ub = 2), 0.5, tolerance = 0.02)
  expect_null(bounded(lb = 1))
  expect_null(bounded(ub = 1))
  expect_null(bounded(lb = "logit(0.6)"))
  # Without a log link sigma itself has to be positive.
  identity <- epidisttree_family(
    brms::lognormal(link_sigma = "identity"),
    onsethosp = brms::lognormal()
  )
  sigma <- function(prior) {
    init <- first_inits(family = identity, prior = prior)[[1]]
    return(init[["Intercept_sigma"]])
  }
  wide <- brms::set_prior("normal(0, 1)", class = "Intercept", dpar = "sigma")
  expect_null(sigma(wide))
  positive <- brms::set_prior(
    "normal(2, 0.4)",
    class = "Intercept", dpar = "sigma"
  )
  expect_equal(sigma(positive), 1.8, tolerance = 0.02)
  # A start on a bound is out of it, whatever the rounding.
  half <- brms::set_prior("normal(0.5, 1)", class = "Intercept", lb = 0)
  expect_null(first_inits(prior = half)[[1]]$Intercept)
})

test_that("a mean that has to be positive does not start below zero", {
  mean_start <- function(family, prior) {
    prior <- brms::set_prior(prior, class = "Intercept")
    return(first_inits(family = family, prior = prior)[[1]]$Intercept)
  }
  gamma <- epidisttree_family(
    stats::Gamma(link = "identity"),
    onsethosp = brms::lognormal()
  )
  expect_null(mean_start(gamma, "normal(0, 10)"))
  by_group <- first_inits(
    brms::bf(mu ~ 0 + grp),
    family = gamma, prior = brms::set_prior("normal(0, 10)", class = "b")
  )
  expect_null(by_group[[1]]$b)
  expect_equal(mean_start(gamma, "normal(5, 1)"), 4.5, tolerance = 0.02)
  # The mean of the log can be negative, as can that of a log link.
  for (family in list(brms::lognormal(), stats::Gamma(link = "log"))) {
    expect_equal(mean_start(family, "normal(0, 10)"), -0.5)
  }
})

# A first fit up to the call to brm(), with the default priors but for `prior`.
fit_with_family <- function(family, formula = brms::bf(mu ~ 1), ...) {
  return(suppressWarnings(suppressMessages(epidist::epidist(
    first_model(formula, ...),
    formula = formula, family = family,
    fn = function(...) list(...)
  ))))
}

test_that("a default prior on a delay needs the link it was made for", {
  for (latent in c(FALSE, TRUE)) {
    # The link of stats::Gamma() is the inverse.
    expect_error(
      fit_with_family(stats::Gamma(), latent = latent),
      "Gamma(link = \"log\")",
      fixed = TRUE
    )
  }
  expect_error(
    fit_with_family(stats::Gamma(link = "identity")), "identity",
    fixed = TRUE
  )
  expect_error(
    fit_with_family(brms::weibull(link = "identity")), "brms::weibull()",
    fixed = TRUE
  )
  expect_error(
    fit_with_family(brms::lognormal(link_sigma = "identity")), "sigma",
    fixed = TRUE
  )
  skip_if_not_installed("flexsurv")
  expect_error(
    fit_with_family(epidist::gengamma(link_Q = "identity")),
    "epidist::gengamma()",
    fixed = TRUE
  )
  # Only the second delay has another link.
  expect_error(
    fit_with_family(epidisttree_family(onsethosp = stats::Gamma())),
    "muonsethosp",
    fixed = TRUE
  )
})

test_that("another link works with a prior for its parameter", {
  inverse <- stats::Gamma()
  own <- brms::set_prior("normal(0.2, 0.05)", class = "Intercept") +
    brms::set_prior(
      "normal(0.2, 0.05)",
      class = "Intercept", dpar = "muonsethosp"
    )
  given <- function(...) {
    return(suppressWarnings(suppressMessages(epidist::epidist(
      first_model(),
      formula = brms::bf(mu ~ 1), family = inverse,
      fn = function(...) list(...), ...
    ))))
  }
  expect_identical(given(prior = own)$formula$family$link, "inverse")
  # The other delay still has its default prior.
  expect_error(given(prior = own[1, ]), "muonsethosp", fixed = TRUE)
  # Without the default priors there is nothing to check.
  expect_no_error(given(prior = own[1, ], merge_priors = FALSE))
})

test_that("the default priors suit every documented family", {
  skip_if_not_installed("flexsurv")
  families <- list(
    brms::lognormal(), brms::lognormal, "lognormal",
    stats::Gamma(link = "log"), "gamma",
    brms::brmsfamily("gamma", link = "log"),
    brms::weibull(), "weibull",
    brms::exponential(), "exponential",
    epidist::gengamma(), "gengamma"
  )
  for (family in families) {
    for (latent in c(FALSE, TRUE)) {
      expect_no_error(
        fit_with_family(epidisttree_family(family), latent = latent)
      )
    }
  }
  expect_no_error(fit_with_family(
    epidisttree_family(stats::Gamma(link = "log"), onsethosp = "weibull")
  ))
})

test_that("an algorithm is given only the settings and starts it takes", {
  for (latent in c(FALSE, TRUE)) {
    given <- function(algorithm) {
      return(suppressWarnings(suppressMessages(epidist::epidist(
        first_model(latent = latent),
        formula = brms::bf(mu ~ 1), family = brms::lognormal(), chains = 3,
        backend = "cmdstanr", algorithm = algorithm,
        fn = function(...) list(...)
      ))))
    }
    settings <- c("metric", "adapt_delta", "control")
    expect_true("metric" %in% names(given("sampling")))
    path <- given("pathfinder")
    expect_length(path$init, 3)
    expect_false(any(settings %in% names(path)))
    for (algorithm in c("meanfield", "fullrank", "laplace")) {
      args <- given(algorithm)
      expect_null(args$init)
      expect_false(any(settings %in% names(args)))
    }
  }
})

test_that("no init is made when no intercept is estimated", {
  s <- fit_args_setup(brms::bf(mu ~ 1, perror = 0, pmiss = 0))
  expect_length(.edt_init_means(s$data, s$family, s$formula), 0)
  args <- epidist::epidist_fit_args(
    s$data, list(chains = 3),
    family = s$family, formula = s$formula
  )
  expect_null(args$init)
})

test_that("an init the user gives is kept", {
  s <- fit_args_setup()
  for (init in list(0, "random", list(list(Intercept = 1)))) {
    args <- epidist::epidist_fit_args(
      s$data, list(init = init),
      family = s$family, formula = s$formula
    )
    expect_identical(args$init, init)
  }
})

test_that("chains default to four for the inits", {
  s <- fit_args_setup()
  args <- epidist::epidist_fit_args(
    s$data, list(),
    family = s$family, formula = s$formula
  )
  expect_length(args$init, 4)
})

test_that("inits are set from a fit's data without attributes", {
  s <- fit_args_setup(brms::bf(mu ~ 1, pmiss ~ 1, perrorreport ~ 1))
  plain <- as.data.frame(s$data)
  attributes(plain) <- attributes(plain)[c("names", "row.names", "class")]
  class(plain) <- c("epidist_tree_model", "data.frame")
  args <- epidist::epidist_fit_args(
    plain, list(chains = 2),
    family = s$family, formula = s$formula
  )
  expect_named(
    args$init[[1]],
    c("Intercept_perror", "Intercept_pmiss", "Intercept_perrorreport"),
    ignore.order = TRUE
  )
})

test_that("the sampler's metric is dense by default", {
  s <- fit_args_setup()
  args <- epidist::epidist_fit_args(
    s$data, list(backend = "cmdstanr"),
    family = s$family, formula = s$formula
  )
  expect_identical(args$metric, "dense_e")
  # rstan takes the metric in its control.
  args <- epidist::epidist_fit_args(
    s$data, list(backend = "rstan", control = list(adapt_delta = 0.9)),
    family = s$family, formula = s$formula
  )
  expect_identical(args$control, list(adapt_delta = 0.9, metric = "dense_e"))
})

test_that("adapt_delta is 0.9 with the default dense metric", {
  s <- fit_args_setup()
  args <- epidist::epidist_fit_args(
    s$data, list(backend = "cmdstanr"),
    family = s$family, formula = s$formula
  )
  expect_identical(args$adapt_delta, 0.9)
  expect_null(args$control$adapt_delta)
  args <- epidist::epidist_fit_args(
    s$data, list(backend = "rstan", control = list(max_treedepth = 12)),
    family = s$family, formula = s$formula
  )
  expect_identical(
    args$control,
    list(max_treedepth = 12, metric = "dense_e", adapt_delta = 0.9)
  )
  expect_null(args$adapt_delta)
})

test_that("an adapt_delta the user gives is kept", {
  s <- fit_args_setup()
  args <- epidist::epidist_fit_args(
    s$data, list(backend = "cmdstanr", adapt_delta = 0.95),
    family = s$family, formula = s$formula
  )
  expect_identical(args$adapt_delta, 0.95)
  args <- epidist::epidist_fit_args(
    s$data, list(backend = "cmdstanr", control = list(adapt_delta = 0.7)),
    family = s$family, formula = s$formula
  )
  expect_identical(args$control$adapt_delta, 0.7)
  expect_null(args$adapt_delta)
  args <- epidist::epidist_fit_args(
    s$data, list(backend = "rstan", control = list(adapt_delta = 0.99)),
    family = s$family, formula = s$formula
  )
  expect_identical(args$control$adapt_delta, 0.99)
})

test_that("adapt_delta is left alone when the metric is not the default", {
  s <- fit_args_setup()
  args <- epidist::epidist_fit_args(
    s$data, list(backend = "cmdstanr", metric = "dense_e"),
    family = s$family, formula = s$formula
  )
  expect_null(args$adapt_delta)
  args <- epidist::epidist_fit_args(
    s$data, list(backend = "rstan", control = list(metric = "dense_e")),
    family = s$family, formula = s$formula
  )
  expect_null(args$control$adapt_delta)
  latent <- s$data
  class(latent) <- c("epidist_tree_latent_model", class(latent))
  args <- epidist::epidist_fit_args(
    latent, list(backend = "cmdstanr"),
    family = s$family, formula = s$formula
  )
  expect_null(args$adapt_delta)
  testthat::local_mocked_bindings(
    .edt_n_sampled_pars = function(...) .edt_dense_max_pars + 1L
  )
  args <- suppressMessages(epidist::epidist_fit_args(
    s$data, list(backend = "cmdstanr"),
    family = s$family, formula = s$formula
  ))
  expect_null(args$adapt_delta)
})

test_that("a metric the user gives is kept", {
  s <- fit_args_setup()
  args <- epidist::epidist_fit_args(
    s$data, list(backend = "cmdstanr", metric = "diag_e"),
    family = s$family, formula = s$formula
  )
  expect_identical(args$metric, "diag_e")
  args <- epidist::epidist_fit_args(
    s$data, list(backend = "rstan", control = list(metric = "unit_e")),
    family = s$family, formula = s$formula
  )
  expect_identical(args$control, list(metric = "unit_e"))
  expect_null(args$metric)
})

test_that("the latent time model keeps the diagonal metric", {
  s <- fit_args_setup()
  latent <- s$data
  class(latent) <- c("epidist_tree_latent_model", class(latent))
  args <- epidist::epidist_fit_args(
    latent, list(backend = "cmdstanr"),
    family = s$family, formula = s$formula
  )
  expect_identical(args$metric, "diag_e")
  args <- epidist::epidist_fit_args(
    latent, list(backend = "cmdstanr", metric = "dense_e"),
    family = s$family, formula = s$formula
  )
  expect_identical(args$metric, "dense_e")
})

test_that("a model with more sampled parameters keeps the diagonal metric", {
  s <- fit_args_setup()
  testthat::local_mocked_bindings(
    .edt_n_sampled_pars = function(...) .edt_dense_max_pars + 1L
  )
  expect_message(
    epidist::epidist_fit_args(
      s$data, list(backend = "cmdstanr"),
      family = s$family, formula = s$formula
    ),
    "diagonal metric"
  )
  args <- suppressMessages(epidist::epidist_fit_args(
    s$data, list(backend = "cmdstanr"),
    family = s$family, formula = s$formula
  ))
  expect_null(args$metric)
  expect_message(
    epidist::epidist_fit_args(
      s$data, list(backend = "cmdstanr"),
      family = s$family, formula = s$formula
    ),
    "dense_e"
  )
})

test_that("a model at the threshold keeps the dense metric", {
  s <- fit_args_setup()
  testthat::local_mocked_bindings(
    .edt_n_sampled_pars = function(...) .edt_dense_max_pars
  )
  expect_no_message(epidist::epidist_fit_args(
    s$data, list(backend = "cmdstanr"),
    family = s$family, formula = s$formula
  ))
  args <- epidist::epidist_fit_args(
    s$data, list(backend = "cmdstanr"),
    family = s$family, formula = s$formula
  )
  expect_identical(args$metric, "dense_e")
})

test_that("sampled parameters are counted as brms counts them", {
  s <- fit_args_setup()
  # mu, sigma, muhosp, sigmahosp, perror and pmiss.
  expect_identical(.edt_n_sampled_pars(s$data, s$family, s$formula), 6L)
  # Two more coefficients.
  fixed <- fit_args_setup(brms::bf(mu ~ 1 + grp))
  expect_identical(
    .edt_n_sampled_pars(fixed$data, fixed$family, fixed$formula), 8L
  )
  # Three levels and a standard deviation.
  random <- fit_args_setup(brms::bf(mu ~ 1 + (1 | grp)))
  expect_identical(
    .edt_n_sampled_pars(random$data, random$family, random$formula), 10L
  )
})

test_that("every kind of term adds the parameters the sampler draws", {
  skip_on_cran()
  # The model without the term samples 6.
  extra <- function(formula) {
    s <- fit_args_setup(formula)
    return(.edt_n_sampled_pars(s$data, s$family, s$formula) - 6L)
  }
  # A coefficient, and three steps that sum to one.
  expect_identical(extra(brms::bf(mu ~ mo(level))), 3L)
  # The size and length scale of the process, and a weight for each basis
  # function or each value of the covariate.
  expect_identical(extra(brms::bf(mu ~ gp(x, k = 20, c = 5 / 4))), 22L)
  n_x <- length(unique(fit_args_setup(brms::bf(mu ~ x))$data$x))
  expect_identical(extra(brms::bf(mu ~ gp(x))), n_x + 2L)
  # A linear part, three basis functions and their standard deviation.
  expect_identical(extra(brms::bf(mu ~ s(x, k = 5))), 5L)
  # A coefficient, two effects for each of three groups, their standard
  # deviations and their correlation.
  expect_identical(extra(brms::bf(mu ~ x + (1 + x | grp))), 10L)
  expect_identical(extra(brms::bf(mu ~ x + (1 + x || grp))), 9L)
  # Four levels replace the intercept.
  expect_identical(extra(brms::bf(mu ~ 0 + factor(level))), 3L)
})

test_that("a large Gaussian process keeps the diagonal metric", {
  s <- fit_args_setup(brms::bf(mu ~ gp(x, k = 60, c = 5 / 4)))
  args <- NULL
  count <- capture_messages({
    args <- epidist::epidist_fit_args(
      s$data, list(backend = "cmdstanr"),
      family = s$family, formula = s$formula
    )
  })
  expect_match(count, "68 sampled parameters", all = FALSE)
  expect_null(args$metric)
})

test_that("a count that fails gives a warning", {
  s <- fit_args_setup()
  s$data$n <- NULL
  args <- list(backend = "cmdstanr")
  expect_warning(
    expect_identical(
      .edt_default_metric(s$data, args, s$family, s$formula), args
    ),
    "diagonal metric"
  )
})

curve_rows <- function() {
  return(data.frame(
    onset = as.Date(c("2025-01-10", "2025-01-12", NA, NA)),
    report = as.Date(c(NA, NA, "2025-01-14", NA)),
    hosp = as.Date(c(NA, NA, NA, "2025-01-16")),
    site = factor(c("a", "b", "a", "b"))
  ))
}

test_that("the latent initial times cover individuals, not window rows", {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  data <- suppressMessages(as_epidist_tree_latent_model(
    curve_rows(), delays,
    obs_date = as.Date("2025-01-25"), max_delay = 10,
    date_min = as.Date("2025-01-01")
  ))
  fam <- epidist::epidist_family(data, family = brms::lognormal())
  form <- epidist::epidist_formula(data, fam, brms::bf(mu ~ 1))
  rows <- suppressMessages(
    epidist::epidist_transform_data_model(data, fam, form)
  )
  expect_gt(nrow(rows), sum(rows$n > 0))
  args <- epidist::epidist_fit_args(rows, list(chains = 1), fam, form)
  u <- args$init[[1]]$edt_zu
  expect_identical(dim(u), c(sum(rows$n > 0), 3L))
})

test_that("latent times missing from a user's init start in the middle", {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  data <- suppressMessages(as_epidist_tree_latent_model(
    curve_rows(), delays,
    obs_date = as.Date("2025-01-25"), max_delay = 10,
    date_min = as.Date("2025-01-01")
  ))
  fam <- epidist::epidist_family(data, family = brms::lognormal())
  form <- epidist::epidist_formula(data, fam, brms::bf(mu ~ 1))
  rows <- suppressMessages(
    epidist::epidist_transform_data_model(data, fam, form)
  )
  init_for <- function(init) {
    return(epidist::epidist_fit_args(
      rows, list(chains = 2, init = init), fam, form
    )$init)
  }
  middle <- matrix(0, sum(rows$n > 0), 3)
  own <- middle + 1
  want <- list(Intercept = 1, edt_zu = middle, edt_zw = middle)

  got <- init_for(list(list(Intercept = 1), list(edt_zw = own)))
  expect_identical(got[[1]], want)
  expect_identical(got[[2]], list(edt_zw = own, edt_zu = middle))

  expect_identical(init_for(function() list(Intercept = 1))(2), want)
  by_chain <- init_for(function(chain_id) list(Intercept = chain_id))
  expect_identical(by_chain(2)$Intercept, 2)
  expect_identical(by_chain(2)$edt_zu, middle)

  for (init in list(0.1, "random", "start.json")) {
    expect_identical(init_for(init), init)
  }
})

test_that("a declaration counts however far it is indented", {
  code <- "parameters {\n  real a;\n    vector<lower=0>[2] b; // two\n}\n"
  expect_identical(
    .edt_parameter_declarations(code), c("real a", "vector[2] b")
  )
  expect_identical(
    .edt_parameter_declarations(code, "generated quantities"), character(0)
  )
})
