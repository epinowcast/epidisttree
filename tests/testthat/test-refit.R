# `update()` with new data. The Stan data of the refit must be those of a
# fresh fit to the same data.

quiet_fit <- function(data, formula = brms::bf(mu ~ 1), ...) {
  return(suppressWarnings(suppressMessages(epidist::epidist(
    data,
    formula = formula, family = brms::lognormal(), empty = TRUE, ...
  ))))
}

# Two data sets have the same root window only with the same first day.
sim <- function(n, seed, primary = "uniform") {
  return(open_sim(n, seed, primary, date_min = as.Date("2024-12-01")))
}

# `update()` reads the number of draws and chains of a fit, which an empty
# one lacks.
refit <- function(fit, newdata, ...) {
  skip_if_not_installed("rstan")
  draws <- list(structure(list(), args = list(control = list())))
  fit$fit <- methods::new(
    methods::getClass("stanfit", where = asNamespace("rstan")),
    sim = list(
      iter = 20, warmup = 10, chains = 1, thin = 1, samples = draws
    )
  )
  return(suppressWarnings(suppressMessages(stats::update(
    fit,
    newdata = newdata, empty = TRUE, recompile = TRUE, ...
  ))))
}

expect_same_stan_data <- function(got, want) {
  got <- brms::standata(got)
  want <- brms::standata(want)
  expect_setequal(names(got), names(want))
  for (name in names(want)) {
    expect_equal(got[[name]], want[[name]], ignore_attr = TRUE, info = name)
  }
  return(invisible(NULL))
}

test_that("update() with new model data matches a fresh fit", {
  formulas <- list(
    brms::bf(mu ~ 1), brms::bf(mu ~ age), brms::bf(mu ~ outcome)
  )
  for (formula in formulas) {
    fit <- quiet_fit(sim(40, 3), formula)
    new <- sim(50, 4)
    expect_same_stan_data(refit(fit, new), quiet_fit(new, formula))
  }
  fit <- quiet_fit(sim(40, 3, "curve"))
  new <- sim(50, 4, "curve")
  expect_same_stan_data(refit(fit, new), quiet_fit(new))
})

test_that("update() keeps the parameters summary() leaves out", {
  fit <- quiet_fit(sim(40, 3), brms::bf(mu ~ 1, perroronset = 0))
  updated <- refit(fit, sim(50, 4))
  printed <- utils::capture.output(print(summary(updated)$formula))
  expect_identical(printed, utils::capture.output(print(summary(fit)$formula)))
  expect_identical(
    trimws(grep(" = ", printed, fixed = TRUE, value = TRUE)),
    "perroronset = 0"
  )
})

test_that("update() with rows of a fit matches a fresh fit to those rows", {
  # `age` differs between individuals, so each is one row of the fit.
  for (primary in c("uniform", "curve")) {
    data <- sim(40, 3, primary)
    data$age <- seq_len(nrow(data)) / 10
    formula <- brms::bf(mu ~ age)
    fit <- quiet_fit(data, formula)
    rows <- fit$data
    drop <- which(rows$n > 0)[c(2, 5, 11)]
    kept <- suppressMessages(data[!data$age %in% rows$age[drop], ])
    expect_same_stan_data(
      refit(fit, rows[-drop, ]), quiet_fit(kept, formula)
    )
  }
})

test_that("update() with rows of a fit keeps the number in each row", {
  fit <- quiet_fit(sim(80, 3))
  expect_gt(max(fit$data$n), 1)
  got <- refit(fit, fit$data[-1, ])
  expect_identical(sum(got$data$n), sum(fit$data$n[-1]))
})

test_that("update() keeps the reach of a kernel set by the fit's prior", {
  kernel_fit <- function(data, ...) {
    return(suppressWarnings(suppressMessages(epidist::epidist(
      data,
      formula = brms::bf(mu ~ 1),
      family = epidisttree_family(
        brms::lognormal(),
        error = c("uniform", "laplace")
      ),
      empty = TRUE, ...
    ))))
  }
  narrow <- brms::set_prior(
    "normal(-1, 0.1)",
    class = "Intercept", dpar = "errorscale"
  )
  data <- sim(40, 3)
  fit <- kernel_fit(data, prior = narrow)
  expect_lt(
    brms::standata(fit)$edt_error_reach,
    brms::standata(kernel_fit(data))$edt_error_reach
  )
  expect_same_stan_data(refit(fit, data), fit)
  expect_same_stan_data(refit(fit, fit$data), fit)
})

test_that("update() of a latent time fit matches a fresh fit", {
  latent <- function(data) {
    class(data) <- c("epidist_tree_latent_model", class(data))
    return(data)
  }
  fit <- quiet_fit(latent(sim(40, 3)))
  new <- latent(sim(50, 4))
  expect_same_stan_data(refit(fit, new), quiet_fit(new))
  got <- refit(fit, fit$data[-(1:3), ])
  expect_identical(brms::standata(got)$edt_Nu, sum(fit$data$n[-(1:3)] > 0))
})

test_that("update() stops for new data it cannot refit", {
  by_outcome <- quiet_fit(sim(40, 3), brms::bf(mu ~ outcome))
  expect_error(
    refit(by_outcome, by_outcome$data[-1, ]), "follows the pathway"
  )
  curve <- quiet_fit(sim(40, 3, "curve"))
  window <- which(curve$data$edt_unit == 0)
  expect_error(
    refit(curve, curve$data[-window[1:2], ]), "days of the root window"
  )
  fit <- quiet_fit(sim(40, 3))
  expect_error(refit(fit, sim(40, 3, "curve")), "primary")
  expect_error(
    refit(fit, sim(40, 3), formula. = brms::bf(mu ~ age)), "formula"
  )
  expect_error(refit(fit, open_sim(50, 4)), "date_min = \"2024-12-01\"")
  expect_error(refit(fit, data.frame(x = 1)), "as_epidist_tree_model")
})

test_that("update() starts as many chains as the fit has", {
  s <- sim(40, 3)
  latent <- s
  class(latent) <- c("epidist_tree_latent_model", class(latent))
  for (data in list(s, latent)) {
    fit <- quiet_fit(data)
    start <- function(newdata = NULL) {
      rows <- newdata %||% fit$data
      class(rows) <- unique(c(class(data), class(rows)))
      return(epidist::epidist_fit_args(
        rows, list(backend = "cmdstanr", newdata = newdata),
        family = fit$family, formula = fit$formula
      ))
    }
    # The number of chains is not known, so it is a function of the chain.
    for (args in list(start(), start(fit$data[-1, ]))) {
      expect_type(args$init, "closure")
      expect_false(identical(args$init(1), args$init(2)))
      expect_identical(args$init(5), args$init(1))
      n_rows <- NROW(args$newdata %||% fit$data)
      if (!is.null(args$init(1)$edt_u)) {
        expect_identical(nrow(args$init(1)$edt_u), n_rows)
      }
    }
  }
})

# Every pathway is known, so `outcome` is a covariate like any other and each
# individual has one row.
known_sim <- function(n, seed) {
  withr::local_seed(seed)
  delays <- epidisttree_delays(
    c("onset", "onset"), c("death", "recovery"),
    pathway = list("died", "recovered")
  )
  data <- simulate_epidisttree(
    n, delays,
    mean = c(5, 8), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-10"),
    pathway_probs = c(died = 0.5, recovered = 0.5)
  )$observed
  data$outcome <- data$pathway
  data$age <- seq_len(nrow(data)) / 10
  return(data)
}

known_model <- function(data) {
  delays <- epidisttree_delays(
    c("onset", "onset"), c("death", "recovery"),
    pathway = list("died", "recovered")
  )
  return(suppressMessages(as_epidist_tree_model(
    data, delays,
    pathway = "pathway", primary = "uniform", max_delay = 40,
    date_min = as.Date("2024-12-01")
  )))
}

test_that("a covariate that differs by known pathway is an ordinary one", {
  formula <- brms::bf(mu ~ outcome + age)
  data <- known_sim(40, 3)
  fit <- quiet_fit(known_model(data), formula)
  expect_length(unique(fit$data$edt_unit), nrow(fit$data))
  # Rows can be left out, as kfold() does.
  dropped <- fit$data$age[1:4]
  expect_same_stan_data(
    refit(fit, fit$data[-(1:4), ]),
    quiet_fit(known_model(data[!data$age %in% dropped, ]), formula)
  )
  expect_length(.edt_fit_pathway_covariates(fit), 0)
})
