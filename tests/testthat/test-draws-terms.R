# Draws of parameters whose terms brms does not evaluate one row at a time, or
# that have a set of columns for each group.

term_people <- function() {
  day <- as.Date("2025-01-01")
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  return(suppressMessages(as_epidist_tree_model(
    data.frame(
      onset = day + 0:15, report = day + 3:18, hosp = day + 5:20,
      age = rep(seq(0, 1, length.out = 8), 2),
      sex = factor(rep(c("f", "m"), each = 8))
    ),
    delays,
    obs_date = Inf, max_delay = 10, primary = "uniform"
  )))
}

# The parameter as brms gives it, with a row of `newdata` in each column.
expect_brms_draws <- function(fit, newdata, dpar, draws) {
  expected <- as.vector(brms::posterior_linpred(
    fit,
    newdata = newdata, dpar = dpar
  ))
  # An exact Gaussian process adds a little noise at each new prediction.
  expect_lt(max(abs(draws - expected)), 0.01)
  return(invisible(NULL))
}

test_that("delay draws take any term of a delay's parameters", {
  skip_on_cran()
  data <- term_people()
  formulas <- list(
    gp = brms::bf(mu ~ gp(age)),
    gp_by = brms::bf(mu ~ gp(age, by = sex)),
    gp_by_k = brms::bf(mu ~ gp(age, by = sex, k = 4, c = 5 / 4)),
    s_by = brms::bf(mu ~ sex + s(age, by = sex, k = 4)),
    nl_gp = brms::bf(mu ~ a + b * age, a ~ 1, b ~ gp(age), nl = TRUE)
  )
  for (name in names(formulas)) {
    fit <- made_up_fit(data, formulas[[name]], ndraws = 5L)
    newdata <- .edt_default_newdata(fit)
    draws <- suppressWarnings(
      epidisttree_delay_parameter_draws(fit, newdata = newdata)
    )
    first <- draws[draws$delay == "onset to report", ]
    expect_length(unique(round(first$mu[first$.draw == 1], 6)), 16)
    expect_brms_draws(fit, newdata, "mu", first$mu)
  }
})

test_that("a row's parameter can use a Gaussian process in a non-linear one", {
  skip_on_cran()
  fit <- made_up_fit(
    term_people(),
    brms::bf(mu ~ a + b * age, b ~ 1, c ~ gp(age), nl = TRUE) +
      brms::nlf(a ~ c * 2),
    ndraws = 5L
  )
  newdata <- .edt_default_newdata(fit)
  prep <- suppressWarnings(.edt_prepare(fit, newdata)$prep)
  mu <- vapply(seq_len(prep$nobs), function(i) {
    return(.edt_get_dpar(prep, "mu", i))
  }, numeric(5))
  expect_brms_draws(fit, newdata, "mu", as.vector(mu))
})

test_that("probability draws take a Gaussian process of the kernel's scale", {
  skip_on_cran()
  fit <- suppressWarnings(suppressMessages(epidist::epidist(
    term_people(),
    formula = brms::bf(mu ~ 1, errorscale ~ gp(age, k = 4, c = 5 / 4)),
    family = epidisttree_family(error = "laplace"), empty = TRUE
  )))
  fit <- add_made_up_draws(fit, 1, 5L)
  newdata <- .edt_default_newdata(fit)
  draws <- suppressWarnings(epidisttree_prob_draws(fit, newdata = newdata))
  one <- draws[draws$event == "onset", ]
  expected <- brms::posterior_linpred(
    fit,
    newdata = newdata, dpar = "errorscale", transform = TRUE
  )
  expect_equal(one$errorscale, as.vector(expected), tolerance = 1e-6)
})
