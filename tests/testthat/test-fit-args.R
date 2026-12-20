fit_args_delay_names <- c(
  "Intercept", "Intercept_sigma", "Intercept_muonsethosp",
  "Intercept_sigmaonsethosp"
)

# Model data and the family and formula a fit of it uses.
fit_args_setup <- function(formula = brms::bf(mu ~ 1)) {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- withr::with_seed(1, simulate_epidisttree(
    30, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-10"),
    obs_date = as.Date("2025-02-10")
  ))
  cd <- suppressMessages(as_epidist_tree_model(
    sim$observed, delays,
    obs_date = as.Date("2025-02-10"), max_delay = 15, primary = "uniform"
  ))
  fam <- epidist::epidist_family(cd, family = brms::lognormal())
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
      init, c(
        "Intercept_perror", "Intercept_pmiss", "Intercept_perrorreport",
        fit_args_delay_names
      ),
      ignore.order = TRUE
    )
    expect_lt(abs(init$Intercept_perror + 3), 0.5 + 1e-12)
    expect_lt(abs(init$Intercept_pmiss + 2), 0.5 + 1e-12)
    expect_lt(abs(init$Intercept_perrorreport), 0.5 + 1e-12)
  }
  # Chains start at different values.
  expect_false(identical(args$init[[1]], args$init[[2]]))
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
    c(
      "Intercept_perror", "Intercept_pmiss", "Intercept_perrorreport",
      fit_args_delay_names
    ),
    ignore.order = TRUE
  )
})

test_that("delays start at the moments of the recorded lags", {
  s <- fit_args_setup()
  args <- epidist::epidist_fit_args(
    s$data, list(chains = 1),
    family = s$family, formula = s$formula
  )
  init <- args$init[[1]]
  # The simulated delays have means 3 and 5 and standard deviations 2 and 3,
  # so the lognormal locations are 0.92 and 1.46 and the scales 0.61 and 0.55.
  expect_equal(init$Intercept, 0.92, tolerance = 0.4)
  expect_equal(init$Intercept_muonsethosp, 1.46, tolerance = 0.4)
  expect_equal(exp(init$Intercept_sigma), 0.61, tolerance = 0.4)
  expect_equal(exp(init$Intercept_sigmaonsethosp), 0.55, tolerance = 0.4)
})
