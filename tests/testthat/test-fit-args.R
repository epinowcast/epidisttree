# Model data and the family and formula a fit of it uses.
fit_args_setup <- function(formula = brms::bf(mu ~ 1),
                           family = brms::lognormal(),
                           prepare = as_epidist_tree_model) {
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
  cd <- suppressMessages(prepare(
    sim$observed, delays,
    obs_date = as.Date("2025-02-10"), max_delay = 15, primary = "uniform"
  ))
  fam <- epidist::epidist_family(cd, family = family)
  form <- epidist::epidist_formula(cd, fam, formula)
  tdata <- suppressMessages(
    epidist::epidist_transform_data_model(cd, fam, form)
  )
  return(list(data = tdata, family = fam, formula = form))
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

# The starting values of three chains of a latent time model with `formula`
# and `family`, or of another model from `prepare`.
shape_inits <- function(formula, family = stats::Gamma(link = "log"),
                        prepare = as_epidist_tree_latent_model) {
  s <- fit_args_setup(formula, family, prepare)
  out <- suppressMessages(epidist::epidist_fit_args(
    s$data, list(chains = 3),
    family = s$family, formula = s$formula
  ))
  return(out$init)
}

test_that("gamma and Weibull shapes start above 1", {
  for (family in list(stats::Gamma(link = "log"), brms::weibull())) {
    inits <- shape_inits(brms::bf(mu ~ 1), family)
    for (dp in c("Intercept_shape", "Intercept_shapeonsethosp")) {
      expect_equal(vapply(inits, `[[`, numeric(1), dp), c(0.5, 1, 1.5))
    }
    expect_identical(inits[[2]]$Intercept_perror, -3)
    expect_false("Intercept" %in% names(inits[[1]]))
  }
})

test_that("families with a bounded density keep the starts of brms", {
  for (family in list(brms::lognormal(), brms::exponential())) {
    expect_named(shape_inits(brms::bf(mu ~ 1), family)[[1]],
      c("Intercept_perror", "Intercept_pmiss", "edt_u_raw", "edt_w_raw"),
      ignore.order = TRUE
    )
  }
})

test_that("the marginal model keeps the starts of brms for shapes", {
  inits <- shape_inits(brms::bf(mu ~ 1), prepare = as_epidist_tree_model)
  expect_named(inits[[1]], c("Intercept_perror", "Intercept_pmiss"),
    ignore.order = TRUE
  )
})

test_that("a shape with no intercept starts at the same value in each group", {
  inits <- shape_inits(brms::bf(mu ~ 1, shape ~ 0 + grp))
  expect_equal(inits[[1]]$b_shape, array(0.5, 3), tolerance = 1e-10)
  expect_equal(inits[[3]]$b_shape, array(1.5, 3), tolerance = 1e-10)
  expect_false("Intercept_shape" %in% names(inits[[1]]))
  inits <- shape_inits(brms::bf(mu ~ 1, shape ~ 0 + grp + x))
  expect_equal(
    inits[[1]]$b_shape, array(c(0.5, 0.5, 0.5, 0), 4),
    tolerance = 1e-10
  )
})

test_that("the other terms of a shape start at zero", {
  # One coefficient is still a vector in Stan.
  init <- shape_inits(brms::bf(mu ~ x, shape ~ x))[[1]]
  expect_identical(init$b_shape, array(0, 1))
  expect_equal(init$Intercept_shape, 0.5)
  expect_false("b" %in% names(init))

  init <- shape_inits(brms::bf(mu ~ 1, shape ~ s(x, k = 4)))[[1]]
  expect_identical(init$bs_shape, array(0, 1))
  expect_identical(init$zs_shape_1_1, array(0, 2))
  expect_false("sds_shape_1" %in% names(init))

  init <- shape_inits(brms::bf(mu ~ (1 | level), shape ~ (1 | grp)))[[1]]
  zero <- grep("^z_", names(init), value = TRUE)
  expect_length(zero, 1)
  expect_identical(init[[zero]], array(0, c(1, 3)))

  # Correlated effects of the mean and shape share one matrix.
  init <- shape_inits(brms::bf(mu ~ (1 | p | grp), shape ~ (1 | p | grp)))[[1]]
  expect_identical(init$z_1, array(0, c(2, 3)))
})

test_that("a fixed shape has no starting value", {
  init <- shape_inits(brms::bf(mu ~ 1, shape = 0.8))[[1]]
  expect_length(grep("_shape$", names(init)), 0)
  expect_equal(init$Intercept_shapeonsethosp, 0.5)
})

test_that("a shape starts at the same value on any link", {
  shape <- exp(c(0.5, 1, 1.5))
  inverse <- list(
    identity = identity, softplus = \(x) log1p(exp(x)),
    squareplus = \(x) (x + sqrt(x^2 + 4)) / 2
  )
  for (link in names(inverse)) {
    inits <- shape_inits(
      brms::bf(mu ~ 1),
      brms::brmsfamily("gamma", link = "log", link_shape = link)
    )
    start <- vapply(inits, `[[`, numeric(1), "Intercept_shape")
    expect_equal(inverse[[link]](start), shape, label = link)
  }
})

test_that("a generalised gamma starts as a gamma with a shape above 1", {
  s <- fit_args_setup(
    brms::bf(mu ~ 1), epidist::gengamma(), as_epidist_tree_latent_model
  )
  links <- .edt_family_info(s$family)$spec$links
  names(links) <- .edt_family_info(s$family)$spec$dpars
  init <- shape_inits(brms::bf(mu ~ 1), epidist::gengamma())[[1]]
  native <- function(dp) {
    return(stats::make.link(links[[dp]])$linkinv(
      init[[paste0("Intercept_", dp)]]
    ))
  }
  # The generalised gamma with `Q = sigma` is the gamma with shape `Q^-2`.
  expect_identical(native("sigma"), native("Q"))
  expect_equal(native("Q")^-2, exp(0.5), tolerance = 1e-10)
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
  u <- args$init[[1]]$edt_u_raw
  expect_identical(dim(u), c(sum(rows$n > 0), 3L))
})
