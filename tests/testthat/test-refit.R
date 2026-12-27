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
  skip_on_cran()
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
  skip_on_cran()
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

test_that("rows can be left out with a growth rate or a fixed root curve", {
  skip_on_cran()
  days <- seq(as.Date("2024-12-01"), as.Date("2025-03-01"), by = "day")
  fixed <- data.frame(date = days, incidence = seq_along(days))
  settings <- list(
    list(primary = "expgrowth"), list(primary = "curve", root_curve = fixed)
  )
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  obs <- withr::with_seed(3, simulate_epidisttree(
    40, delays,
    mean = c(3, 5), sd = c(2, 3), start = as.Date("2025-01-01"),
    end = as.Date("2025-03-01"), obs_date = as.Date("2025-03-01")
  ))$observed
  obs$age <- seq_len(nrow(obs)) / 10
  for (setting in settings) {
    build <- function(rows) {
      return(suppressMessages(do.call(as_epidist_tree_model, c(
        list(
          rows, delays,
          obs_date = as.Date("2025-03-01"), max_delay = 30,
          date_min = as.Date("2024-12-01")
        ),
        setting
      ))))
    }
    formula <- brms::bf(mu ~ age)
    fit <- quiet_fit(build(obs), formula)
    kept <- obs[!obs$age %in% fit$data$age[1:4], ]
    got <- refit(fit, fit$data[-(1:4), ])
    expect_same_stan_data(got, quiet_fit(build(kept), formula))
    # The rows left out can be predicted from the refit.
    held_out <- newdata_prep(got, fit$data[1:4, ])
    withr::local_options(epidisttree.stan_log_lik = FALSE)
    expect_true(is.finite(held_out$family$log_lik(1L, held_out)))
  }
})

test_that("update() with last contact dates matches a fresh fit", {
  skip_on_cran()
  contact_sim <- function(n, seed) {
    delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
    last <- as.Date("2025-03-01")
    obs <- withr::with_seed(seed, simulate_epidisttree(
      n, delays,
      mean = c(3, 5), sd = c(2, 3), start = as.Date("2025-01-01"),
      end = last, obs_date = last
    ))$observed
    events <- obs[c("onset", "report", "hosp")]
    obs$contact <- do.call(pmax, c(events, na.rm = TRUE)) + 1:3
    obs$contact <- pmin(obs$contact, last)
    obs$age <- seq_len(nrow(obs)) / 10
    return(suppressMessages(as_epidist_tree_model(
      obs, delays,
      obs_date = last, last_contact = "contact", max_delay = 30,
      primary = "uniform", date_min = as.Date("2024-12-01")
    )))
  }
  data <- contact_sim(40, 3)
  formula <- brms::bf(mu ~ age)
  fit <- quiet_fit(data, formula)
  expect_true(any(fit$data$edt_tcens < fit$data$edt_tobs))
  new <- contact_sim(50, 4)
  expect_same_stan_data(refit(fit, new), quiet_fit(new, formula))
  # The same number of rows as the fit, and fewer.
  rows <- quiet_fit(new, formula)$data[seq_len(nrow(fit$data)), ]
  same_size <- suppressMessages(new[new$age %in% rows$age, ])
  expect_same_stan_data(refit(fit, rows), quiet_fit(same_size, formula))
  fewer <- suppressMessages(data[!data$age %in% fit$data$age[1:4], ])
  expect_same_stan_data(
    refit(fit, fit$data[-(1:4), ]), quiet_fit(fewer, formula)
  )
})

test_that("update() with rows of a fit keeps the number in each row", {
  fit <- quiet_fit(sim(80, 3))
  expect_gt(max(fit$data$n), 1)
  got <- refit(fit, fit$data[-1, ])
  expect_identical(sum(got$data$n), sum(fit$data$n[-1]))
})

test_that("update() keeps the reach of a kernel set by the fit's prior", {
  skip_on_cran()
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

# Every pathway is known, so `outcome` is a covariate like any other and each
# individual has one row.
known_sim <- function(n, seed) {
  withr::local_seed(seed)
  delays <- epidisttree_delays(
    c("onset", "onset"), c("death", "recovery"),
    pathway = list("died", "recovered")
  )
  obs <- simulate_epidisttree(
    n, delays,
    mean = c(5, 8), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-10"),
    pathway_probs = c(died = 0.5, recovered = 0.5)
  )$observed
  obs$outcome <- obs$pathway
  obs$age <- seq_len(nrow(obs)) / 10
  return(obs)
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
  # Rows can be left out.
  dropped <- fit$data$age[1:4]
  expect_same_stan_data(
    refit(fit, fit$data[-(1:4), ]),
    quiet_fit(known_model(data[!data$age %in% dropped, ]), formula)
  )
  expect_length(.edt_fit_pathway_covariates(fit), 0)
  # The default rows of a fit number its pathways and do not name them.
  expect_setequal(.edt_default_newdata(fit)$outcome, c("died", "recovered"))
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
      if (inherits(data, "epidist_tree_latent_model")) {
        middle <- matrix(0, n_rows, length(attr(s, "structure")$events))
        expect_identical(args$init(1)$edt_zu, middle)
        expect_identical(args$init(1)$edt_zw, middle)
      }
    }
  }
  # A list from the user gets the times of the rows of the new data.
  rows <- fit$data[-1, ]
  class(rows) <- unique(c(class(latent), class(rows)))
  args <- epidist::epidist_fit_args(
    rows, list(newdata = fit$data[-1, ], init = list(list(Intercept = 1))),
    family = fit$family, formula = fit$formula
  )
  expect_identical(args$init[[1]]$Intercept, 1)
  expect_identical(args$init[[1]]$edt_zu, middle)
})

# The program `log_lik()` runs in Stan, without compiling it.
log_lik_code <- function(fit) {
  skip_if_not_installed("cmdstanr")
  said <- new.env()
  local_mocked_bindings(
    .edt_log_lik_model = function(code) {
      said$code <- code
      return(NULL)
    }
  )
  withr::local_options(epidisttree.stan_log_lik = TRUE)
  .edt_stan_log_lik(newdata_prep(fit))
  return(said$code)
}

test_that("log_lik() of a fit keeps its own code when its family is reused", {
  data <- sim(40, 3)
  # The offset of one event changes the code of the likelihood.
  other <- brms::bf(mu ~ 1, perrorhosp ~ 1)
  fit <- quiet_fit(data)
  code <- log_lik_code(fit)
  expect_false(identical(code, log_lik_code(quiet_fit(data, other))))
  other <- epidist::epidist_formula(data, fit$family, other)
  epidist::epidist_stancode(
    epidist::epidist_transform_data_model(data, fit$family, other),
    family = fit$family, formula = other
  )
  expect_identical(log_lik_code(fit), code)
})

test_that("a refit does not change the reach of the first fit's kernel", {
  skip_on_cran()
  kernel_fit <- function(sd) {
    return(suppressWarnings(suppressMessages(epidist::epidist(
      sim(40, 3),
      formula = brms::bf(mu ~ 1),
      family = epidisttree_family(
        "lognormal",
        error = c("uniform", "laplace")
      ),
      prior = kernel_prior(sd), empty = TRUE
    ))))
  }
  kernel_prior <- function(sd) {
    return(brms::set_prior(
      sprintf("normal(0, %s)", sd),
      class = "Intercept", dpar = "errorscale"
    ))
  }
  reach <- function(fit) brms::standata(fit)$edt_error_reach
  fit <- kernel_fit(0.1)
  wide <- refit(fit, sim(50, 4), prior = kernel_prior(0.8))
  expect_gt(reach(wide), reach(fit))
  # Refitted again, each keeps the reach of its own prior.
  expect_identical(reach(refit(fit, sim(50, 4))), reach(fit))
  expect_identical(reach(refit(wide, sim(50, 4))), reach(wide))
})

test_that("update() keeps the names of the parameters the model fixes", {
  data <- sim(40, 3)
  formula <- brms::bf(mu ~ 1)
  fit <- quiet_fit(data, formula)
  fixed <- attr(fit$formula, "edt_defaults")
  expect_gt(length(fixed), 0)
  again <- refit(fit, sim(50, 4))
  expect_identical(attr(again$formula, "edt_defaults"), fixed)
})

# The prior of a fit as a data frame, in a fixed order.
fit_prior <- function(fit) {
  p <- as.data.frame(brms::prior_summary(fit))
  p <- p[c("class", "coef", "group", "dpar", "nlpar", "prior", "source")]
  p <- p[do.call(order, p), ]
  rownames(p) <- NULL
  return(p)
}

expect_same_prior <- function(got, want) {
  expect_identical(fit_prior(got), fit_prior(want))
  # The priors add to totals that differ in name, by who set each.
  code <- function(fit) {
    return(gsub(
      "lprior_NA", "lprior", brms::stancode(fit, version = FALSE),
      fixed = TRUE
    ))
  }
  expect_identical(code(got), code(want))
  return(invisible(NULL))
}

sigma_prior <- brms::set_prior(
  "normal(1, 0.5)",
  class = "Intercept", dpar = "sigma"
)

test_that("update() with a prior keeps the other priors of the fit", {
  skip_on_cran()
  latent <- function(data) {
    class(data) <- c("epidist_tree_latent_model", class(data))
    return(data)
  }
  for (as_model in list(identity, latent)) {
    data <- as_model(sim(40, 3, primary = "curve"))
    # A curve with a penalty, as the default one has no `sds`.
    smooth <- brms::bf(mu ~ 1, lroot ~ s(root_day, k = 6))
    fit <- quiet_fit(data, smooth)
    # One parameter, and every smooth of the root curve.
    curve <- brms::set_prior("normal(0, 3)", class = "sds", dpar = "lroot")
    for (prior in list(sigma_prior, curve)) {
      want <- quiet_fit(data, smooth, prior = prior)
      set <- fit_prior(want)
      expect_true(prior$prior %in% set$prior[set$class == prior$class])
      expect_same_prior(refit(fit, NULL, prior = prior), want)
      expect_same_prior(refit(fit, data, prior = prior), want)
    }
  }
})

test_that("update() keeps the priors the user has set, and new ones win", {
  skip_on_cran()
  data <- sim(40, 3)
  pmiss <- function(sd) {
    return(brms::set_prior(
      sprintf("normal(0, %s)", sd),
      class = "Intercept", dpar = "pmiss"
    ))
  }
  fit <- quiet_fit(data, prior = pmiss(1))
  want <- quiet_fit(data, prior = pmiss(1) + sigma_prior)
  once <- refit(fit, NULL, prior = sigma_prior)
  expect_same_prior(once, want)
  # Through a second update, with and without a new prior.
  expect_same_prior(refit(once, data), want)
  again <- quiet_fit(data, prior = pmiss(2) + sigma_prior)
  expect_same_prior(refit(once, NULL, prior = pmiss(2)), again)
  expect_same_prior(refit(once, data, prior = pmiss(2)), again)
  # The first fit is as it was.
  expect_same_prior(refit(fit, data), fit)
})

test_that("update() with a prior and a formula drops priors without a term", {
  skip_on_cran()
  data <- sim(40, 3)
  data$age <- rep_len(c("old", "young"), nrow(data))
  age <- brms::set_prior("normal(0, 1)", class = "b", coef = "ageyoung")
  fit <- quiet_fit(data, brms::bf(mu ~ age), prior = age)
  got <- refit(fit, NULL, formula. = . ~ 1, prior = sigma_prior)
  p <- fit_prior(got)
  expect_false("ageyoung" %in% p$coef)
  want <- fit_prior(quiet_fit(data, prior = sigma_prior))
  expect_identical(p, want)
})

test_that("update() with a prior keeps to a fit without our defaults", {
  skip_on_cran()
  data <- sim(40, 3)
  pmiss <- brms::set_prior(
    "normal(0, 1)",
    class = "Intercept", dpar = "pmiss"
  )
  fit <- quiet_fit(data, prior = pmiss, merge_priors = FALSE)
  want <- quiet_fit(data, prior = pmiss + sigma_prior, merge_priors = FALSE)
  expect_same_prior(refit(fit, NULL, prior = sigma_prior), want)
  expect_same_prior(refit(fit, data, prior = sigma_prior), want)
})

test_that("update() keeps one prior written as Stan code, and no more", {
  skip_on_cran()
  data <- sim(40, 3)
  code <- function(sd) {
    return(brms::set_prior(
      sprintf("target += normal_lpdf(Intercept_pmiss | 0, %s)", sd),
      check = FALSE
    ))
  }
  fit <- quiet_fit(data, prior = code(1))
  for (newdata in list(NULL, data)) {
    got <- refit(fit, newdata, prior = sigma_prior)
    expect_match(brms::stancode(got), "Intercept_pmiss | 0, 1)", fixed = TRUE)
    expect_no_error(refit(fit, newdata, prior = code(1)))
    expect_error(
      refit(fit, newdata, prior = code(2)), "cannot keep more than one prior"
    )
  }
  two <- quiet_fit(data, prior = code(1) + code(2))
  expect_error(
    refit(two, NULL, prior = sigma_prior), "cannot keep more than one prior"
  )
  bare <- quiet_fit(data, prior = code(1) + code(2), merge_priors = FALSE)
  expect_error(
    refit(bare, NULL, formula. = brms::bf(. ~ ., perrorhosp ~ 1)),
    "cannot keep more than one prior"
  )
})

# The first fit has every covariate the changes use, through pmiss, as the data
# of a fit keep only the variables of its formula.
formula_changes <- function() {
  bf <- brms::bf
  return(list(
    "covariate of a delay" = list(bf(mu ~ 1), bf(. ~ grp)),
    "covariate of a later delay" = list(
      bf(mu ~ 1), bf(. ~ ., sigmadeath ~ grp)
    ),
    "covariate taken out" = list(bf(mu ~ grp), bf(. ~ 1)),
    "curve by group" = list(
      bf(mu ~ 1, lroot ~ root_day), bf(. ~ ., lroot ~ root_day:grp)
    ),
    "curve with a level by group" = list(
      bf(mu ~ 1, lroot ~ root_day), bf(. ~ ., lroot ~ grp * root_day)
    ),
    "level by group taken out" = list(
      bf(mu ~ 1, lroot ~ grp * root_day), bf(. ~ ., lroot ~ root_day)
    ),
    "smooth by group" = list(
      bf(mu ~ 1), bf(. ~ ., lroot ~ s(root_day, by = grp, k = 4))
    ),
    "smooth to a line" = list(bf(mu ~ 1), bf(. ~ ., lroot ~ root_day)),
    "pathway probability" = list(bf(mu ~ 1), bf(. ~ ., ppathdead ~ grp)),
    "offset of perror" = list(bf(mu ~ 1), bf(. ~ ., perrorhosp ~ 1)),
    "covariate of perror" = list(bf(mu ~ 1), bf(. ~ ., perror ~ grp))
  ))
}

test_that("update() with a formula matches a first fit with it", {
  skip_on_cran()
  latent <- function(data) {
    class(data) <- c("epidist_tree_latent_model", class(data))
    return(data)
  }
  for (as_model in list(identity, latent)) {
    data <- as_model(sim(40, 3, primary = "curve"))
    data$grp <- factor(data$grp)
    changes <- formula_changes()
    for (name in names(changes)) {
      old <- changes[[name]][[1]] + brms::lf(pmiss ~ grp)
      new <- stats::update(old, changes[[name]][[2]])
      fit <- quiet_fit(data, old)
      want <- quiet_fit(data, new)
      got <- refit(fit, NULL, formula. = changes[[name]][[2]])
      expect_same_stan_data(got, want)
      expect_same_prior(got, want)
    }
  }
})

test_that("update() takes a formula and data together", {
  skip_on_cran()
  # The covariate is not in the data of the fit.
  new <- sim(50, 4)
  fit <- quiet_fit(sim(40, 3))
  want <- quiet_fit(new, brms::bf(mu ~ age))
  got <- refit(fit, new, formula. = . ~ age)
  expect_same_stan_data(got, want)
  expect_same_prior(got, want)
  for (change in list(
    brms::bf(. ~ age), brms::bf(. ~ ., perror ~ age),
    brms::bf(. ~ ., sigmadeath ~ (1 | age))
  )) {
    expect_error(refit(fit, NULL, formula. = change), "Give the data in")
  }
  # With data given, the advice to give them would be wrong.
  message <- tryCatch(
    refit(fit, new, formula. = . ~ nowhere),
    error = conditionMessage
  )
  expect_match(message, "cannot build the model", fixed = TRUE)
  expect_no_match(message, "Give the data in", fixed = TRUE)
  # A covariate that follows the pathway needs the individuals.
  got <- refit(fit, new, formula. = . ~ outcome)
  by_outcome <- quiet_fit(new, brms::bf(mu ~ outcome))
  expect_same_stan_data(got, by_outcome)
  # Without them its formula cannot change, but its priors can.
  expect_error(
    refit(by_outcome, NULL, formula. = . ~ 1), "follows the pathway"
  )
  want <- quiet_fit(new, brms::bf(mu ~ outcome), prior = sigma_prior)
  expect_same_prior(refit(by_outcome, NULL, prior = sigma_prior), want)
})

test_that("update() with a formula and a prior matches a first fit", {
  skip_on_cran()
  data <- sim(40, 3)
  formula <- brms::bf(mu ~ 1, perrorhosp ~ 1)
  fit <- quiet_fit(data)
  want <- quiet_fit(data, formula, prior = sigma_prior)
  got <- refit(
    fit, NULL,
    formula. = brms::bf(. ~ ., perrorhosp ~ 1), prior = sigma_prior
  )
  expect_same_stan_data(got, want)
  expect_same_prior(got, want)
  # A later update() has the prior of this one, and the first fit its own.
  expect_same_prior(refit(got, data), want)
  pmiss <- brms::set_prior(
    "normal(0, 1)",
    class = "Intercept", dpar = "pmiss"
  )
  again <- quiet_fit(data, formula, prior = sigma_prior + pmiss)
  expect_same_prior(refit(got, NULL, prior = pmiss), again)
  expect_same_prior(
    refit(fit, NULL, prior = pmiss), quiet_fit(data, prior = pmiss)
  )
  # The fit has none of our defaults, so the refit gets none.
  bare <- quiet_fit(data, prior = sigma_prior, merge_priors = FALSE)
  want <- quiet_fit(data, formula, prior = sigma_prior, merge_priors = FALSE)
  got <- refit(bare, NULL, formula. = brms::bf(. ~ ., perrorhosp ~ 1))
  expect_same_prior(got, want)
})

test_that("a parameter freed through another one is free after update()", {
  skip_on_cran()
  # With nobody censored pmiss is fixed, unless one of its offsets is not.
  delays <- epidisttree_delays("onset", "report")
  days <- as.Date("2025-01-01") + rep(0:9, 4)
  linelist <- data.frame(onset = days, report = days + rep(1:4, 10))
  data <- suppressMessages(as_epidist_tree_model(
    linelist, delays,
    obs_date = Inf, max_delay = 10, primary = "uniform"
  ))
  fit <- quiet_fit(data)
  expect_false(is.null(fit$formula$pfix$pmiss))
  want <- quiet_fit(data, brms::bf(mu ~ 1, pmissreport ~ 1))
  got <- refit(fit, NULL, formula. = brms::bf(. ~ ., pmissreport ~ 1))
  expect_same_stan_data(got, want)
  expect_same_prior(got, want)
})

test_that("a second update() works out the fixed parameters again", {
  skip_on_cran()
  days <- as.Date("2025-01-01") + rep(0:9, 4)
  linelist <- data.frame(
    onset = days, report = days + rep(1:4, 10),
    site = rep(c("a", "b"), 20), stringsAsFactors = FALSE
  )
  data <- suppressMessages(as_epidist_tree_model(
    linelist, epidisttree_delays("onset", "report"),
    obs_date = Inf, max_delay = 10, primary = "uniform"
  ))
  fit <- quiet_fit(data, brms::bf(mu ~ site))
  first <- refit(fit, NULL, formula. = brms::bf(. ~ ., sigma ~ site))
  got <- refit(first, NULL, formula. = brms::bf(. ~ ., pmissreport ~ 1))
  want <- quiet_fit(
    data, brms::bf(mu ~ site, sigma ~ site, pmissreport ~ 1)
  )
  expect_same_stan_data(got, want)
  expect_same_prior(got, want)
  # The values we fix are still told from those of the user.
  expect_setequal(.edt_default_dpars(first), .edt_default_dpars(fit))
  expect_gt(length(.edt_default_dpars(fit)), 0)
  expect_false("pmissreport" %in% .edt_default_dpars(got))
  shown <- function(fit) {
    f <- fit$formula
    attr(f, "edt_defaults") <- .edt_default_dpars(fit)
    return(utils::capture.output(print.epidisttree_formula(f)))
  }
  expect_false(any(grepl("pmiss", shown(first), fixed = TRUE)))
})

test_that("a refit after a new formula knows what the model fixed", {
  skip_on_cran()
  first <- sim(40, 3)
  kernel <- epidisttree_family(
    brms::lognormal(),
    error = c("uniform", "laplace")
  )
  fit <- suppressWarnings(suppressMessages(epidist::epidist(
    first,
    formula = brms::bf(mu ~ grp), family = kernel, empty = TRUE
  )))
  changed <- refit(fit, NULL, formula. = brms::bf(. ~ ., perrorhosp ~ grp))
  fixed <- setdiff(.edt_default_dpars(fit), "perrorhosp")
  expect_gt(length(fixed), 0)
  expect_setequal(.edt_default_dpars(changed), fixed)
  scale <- brms::set_prior(
    "normal(1.5, 0.5)",
    class = "Intercept", dpar = "errorscale"
  )
  expect_setequal(.edt_default_dpars(refit(changed, sim(50, 4))), fixed)
  again <- refit(changed, NULL, prior = scale)
  expect_setequal(.edt_default_dpars(again), fixed)
  # And one more formula after that.
  again <- refit(again, NULL, formula. = brms::bf(. ~ ., pmisshosp ~ grp))
  expect_setequal(.edt_default_dpars(again), setdiff(fixed, "pmisshosp"))
})

test_that("chains of updates match a first fit", {
  skip_on_cran()
  latent <- function(data) {
    class(data) <- c("epidist_tree_latent_model", class(data))
    return(data)
  }
  wide <- brms::set_prior(
    "normal(1.5, 0.5)",
    class = "Intercept", dpar = "errorscale"
  )
  offset <- brms::bf(. ~ ., perrorhosp ~ grp)
  shape <- brms::bf(. ~ ., sigma ~ grp)
  for (as_model in list(identity, latent)) {
    data <- as_model(sim(40, 3))
    new <- as_model(sim(50, 4))
    first <- function(data, formula, prior = NULL) {
      return(suppressWarnings(suppressMessages(epidist::epidist(
        data,
        formula = formula, prior = prior, empty = TRUE,
        family = epidisttree_family(
          brms::lognormal(),
          error = c("uniform", "laplace")
        )
      ))))
    }
    same <- function(got, want) {
      expect_same_stan_data(got, want)
      expect_same_prior(got, want)
      expect_setequal(.edt_default_dpars(got), .edt_default_dpars(want))
      expect_identical(
        got$family$edt_store$error_reach, want$family$edt_store$error_reach
      )
      return(invisible(NULL))
    }
    one <- brms::bf(mu ~ grp, perrorhosp ~ grp)
    two <- brms::bf(mu ~ grp, perrorhosp ~ grp, sigma ~ grp)
    fit <- first(data, brms::bf(mu ~ grp))
    changed <- refit(fit, NULL, formula. = offset)
    same(refit(changed, new), first(new, one))
    widened <- refit(changed, NULL, prior = wide)
    same(widened, first(data, one, wide))
    same(refit(widened, new), first(new, one, wide))
    same(refit(widened, NULL, formula. = shape), first(data, two, wide))
  }
})

test_that("a fit keeps its own settings when its family is used again", {
  skip_on_cran()
  scale <- function(mean) {
    return(brms::set_prior(
      sprintf("normal(%s, 0.1)", mean),
      class = "Intercept", dpar = "errorscale"
    ))
  }
  pmiss <- brms::set_prior(
    "normal(0, 1)",
    class = "Intercept", dpar = "pmiss"
  )
  for (model in c("epidist_tree_model", "epidist_tree_latent_model")) {
    data <- sim(40, 3)
    class(data) <- unique(c(model, class(data)))
    fit <- suppressWarnings(suppressMessages(epidist::epidist(
      data,
      formula = brms::bf(mu ~ 1), prior = scale(-1) + pmiss, empty = TRUE,
      family = epidisttree_family(
        brms::lognormal(),
        error = c("uniform", "laplace")
      )
    )))
    by_data <- refit(fit, data)
    by_prior <- refit(fit, NULL, prior = sigma_prior)
    fixed <- .edt_default_dpars(fit)
    # Another model built by hand, with other parameters fixed.
    formula <- epidist::epidist_formula(
      data, fit$family, brms::bf(mu ~ 1, perrorhosp ~ 1)
    )
    built <- suppressMessages(
      epidist::epidist_transform_data_model(data, fit$family, formula)
    )
    suppressMessages(epidist::epidist_stancode(
      built,
      family = fit$family, formula = formula,
      prior = epidist::epidist_prior(built, fit$family, formula, scale(1.5))
    ))
    expect_identical(.edt_default_dpars(fit), fixed)
    expect_same_stan_data(refit(fit, data), by_data)
    expect_same_prior(refit(fit, NULL, prior = sigma_prior), by_prior)
  }
})

test_that("chains of updates with a covariate of the pathway match", {
  skip_on_cran()
  first <- sim(40, 3)
  new <- sim(50, 4)
  by_outcome <- brms::bf(mu ~ outcome)
  fit <- quiet_fit(first)
  changed <- refit(fit, new, formula. = by_outcome)
  same <- function(got, want) {
    expect_same_stan_data(got, want)
    expect_same_prior(got, want)
    expect_setequal(.edt_default_dpars(got), .edt_default_dpars(want))
    return(invisible(NULL))
  }
  same(changed, quiet_fit(new, by_outcome))
  same(refit(changed, first), quiet_fit(first, by_outcome))
  prior <- refit(changed, NULL, prior = sigma_prior)
  same(prior, quiet_fit(new, by_outcome, prior = sigma_prior))
  same(
    refit(prior, first), quiet_fit(first, by_outcome, prior = sigma_prior)
  )
  same(
    refit(prior, first, formula. = brms::bf(. ~ ., perrorhosp ~ outcome)),
    quiet_fit(
      first, brms::bf(mu ~ outcome, perrorhosp ~ outcome),
      prior = sigma_prior
    )
  )
  same(
    refit(prior, first, formula. = . ~ 1),
    quiet_fit(first, prior = sigma_prior)
  )
})

test_that("update() changes the formula of a fit with a non-linear one", {
  skip_on_cran()
  data <- sim(40, 3)
  data$x <- data$age / 80
  curve <- function(...) {
    return(brms::bf(mu ~ a - x * b, a ~ 1, b ~ 1, ..., nl = TRUE))
  }
  prior <- brms::set_prior("normal(0, 1)", nlpar = "a") +
    brms::set_prior("normal(0, 1)", nlpar = "b")
  fit <- quiet_fit(data, curve(), prior = prior)
  # brms may give the parameters in another order.
  lines <- function(fit) {
    code <- brms::stancode(fit, version = FALSE)
    code <- gsub("lprior_NA", "lprior", code, fixed = TRUE)
    return(sort(strsplit(code, "\n", fixed = TRUE)[[1]]))
  }
  same <- function(change, formula) {
    got <- refit(fit, NULL, formula. = change)
    want <- quiet_fit(data, formula, prior = prior)
    expect_same_stan_data(got, want)
    expect_identical(fit_prior(got), fit_prior(want))
    expect_identical(lines(got), lines(want))
    return(invisible(NULL))
  }
  same(brms::bf(. ~ ., sigma ~ x), curve(sigma ~ x))
  same(
    brms::bf(. ~ ., a ~ x), brms::bf(mu ~ a - x * b, a ~ x, b ~ 1, nl = TRUE)
  )
  same(
    brms::bf(mu ~ a + x * b, nl = TRUE),
    brms::bf(mu ~ a + x * b, a ~ 1, b ~ 1, nl = TRUE)
  )
  linear <- quiet_fit(data, brms::bf(mu ~ x))
  expect_error(refit(linear, NULL, formula. = curve()), "to a non-linear one")
})

test_that("update() takes the formula of one parameter on its own", {
  skip_on_cran()
  data <- sim(40, 3)
  fit <- quiet_fit(data, brms::bf(mu ~ grp))
  want <- quiet_fit(data, brms::bf(mu ~ grp, sigma ~ grp, perrorhosp ~ 1))
  both <- c(brms::lf(sigma ~ grp), brms::lf(perrorhosp ~ 1))
  got <- refit(fit, NULL, formula. = both)
  expect_same_stan_data(got, want)
  expect_same_prior(got, want)
  want <- quiet_fit(data, brms::bf(mu ~ grp, sigma ~ grp))
  got <- refit(fit, NULL, formula. = brms::lf(sigma ~ grp))
  expect_same_prior(got, want)
})

test_that("update() gives an uncentred formula the priors of a first fit", {
  skip_on_cran()
  data <- sim(40, 3)
  centred <- brms::bf(mu ~ 1, sigma ~ grp, pmiss ~ grp)
  uncentred <- brms::bf(mu ~ 1) +
    brms::lf(sigma ~ grp, center = FALSE) +
    brms::lf(pmiss ~ grp, center = FALSE)
  first <- quiet_fit(data)
  want <- quiet_fit(data, uncentred)
  expect_same_prior(refit(first, data, formula. = uncentred), want)
  expect_same_prior(
    refit(quiet_fit(data, centred), NULL, formula. = uncentred), want
  )
  expect_same_prior(
    refit(want, NULL, formula. = centred), quiet_fit(data, centred)
  )
})

test_that("update() changes a root curve to and from a non-linear one", {
  skip_on_cran()
  data <- sim(40, 3, primary = "curve")
  prior <- brms::set_prior("normal(0, 1)", nlpar = "a")
  bent <- c(brms::nlf(lroot ~ a * root_day), brms::lf(a ~ 1))
  formula <- brms::bf(mu ~ 1) + bent
  want <- quiet_fit(data, formula, prior = prior)
  got <- refit(quiet_fit(data), NULL, formula. = bent, prior = prior)
  expect_same_stan_data(got, want)
  expect_same_prior(got, want)
  expect_error(
    refit(want, NULL, formula. = brms::lf(lroot ~ s(root_day, k = 4))),
    "non-linear formula of .*lroot.* to a linear one"
  )
})

test_that("update() sets the reach of a kernel for its prior and formula", {
  skip_on_cran()
  latent <- function(data) {
    class(data) <- c("epidist_tree_latent_model", class(data))
    return(data)
  }
  reach <- function(fit) brms::standata(fit)$edt_error_reach
  wide <- brms::set_prior(
    "normal(1.5, 0.5)",
    class = "Intercept", dpar = "errorscale"
  )
  effect <- brms::set_prior(
    "normal(1, 0.5)",
    class = "b", coef = "grpb", dpar = "errorscale"
  )
  old <- brms::bf(mu ~ 1, pmiss ~ grp)
  by_group <- brms::bf(. ~ ., errorscale ~ grp)
  for (as_model in list(identity, latent)) {
    data <- as_model(sim(40, 3))
    data$grp <- factor(data$grp)
    first <- function(...) {
      return(suppressWarnings(suppressMessages(epidist::epidist(
        data,
        family = epidisttree_family(
          brms::lognormal(),
          error = c("uniform", "laplace")
        ),
        empty = TRUE, ...
      ))))
    }
    fit <- first(formula = old)
    want <- first(formula = old, prior = wide)
    got <- refit(fit, NULL, prior = wide)
    expect_false(reach(want) == reach(fit))
    expect_same_stan_data(got, want)
    expect_same_prior(got, want)
    want <- first(formula = stats::update(old, by_group), prior = effect)
    got <- refit(fit, NULL, formula. = by_group, prior = effect)
    expect_false(reach(want) == reach(fit))
    expect_same_stan_data(got, want)
    expect_same_prior(got, want)
    # A later update() keeps the reach of this one.
    expect_identical(reach(refit(got, data)), reach(want))
  }
})

test_that("a covariate given to a delay by update() is in the likelihood", {
  skip_if_no_cmdstan()
  skip_if_not_installed("callr")
  data <- sim(40, 3)
  data$grp <- factor(data$grp)
  fit <- quiet_fit(data, brms::bf(mu ~ 1, pmiss ~ grp))
  got <- refit(fit, NULL, formula. = . ~ grp)
  want <- quiet_fit(data, brms::bf(mu ~ grp, pmiss ~ grp))
  # The effect has a flat prior, so only the likelihood can change with it.
  p <- fit_prior(got)
  expect_false(any(nzchar(p$prior[p$class == "b" & !nzchar(p$dpar)])))
  # The log density with the effect at 0 and at 1, for each set of data.
  lp <- callr::r(
    function(code, data, path, cargs) {
      cmdstanr::set_cmdstan_path(path)
      mod <- do.call(cmdstanr::cmdstan_model, c(
        list(cmdstanr::write_stan_file(code)), cargs,
        list(force_recompile = TRUE, quiet = TRUE)
      ))
      return(vapply(data, function(d) {
        fit <- suppressWarnings(mod$sample(
          data = d, chains = 1, iter_warmup = 5, iter_sampling = 1,
          refresh = 0, show_messages = FALSE, init = 0.1, seed = 1
        ))
        u <- fit$unconstrain_draws(format = "draws_matrix")[1, ] * 0 + 0.1
        pars <- fit$constrain_variables(
          as.numeric(u),
          transformed_parameters = FALSE, generated_quantities = FALSE
        )
        return(vapply(c(0, 1), function(b) {
          pars$b[] <- b
          return(fit$log_prob(fit$unconstrain_variables(pars)))
        }, numeric(1)))
      }, numeric(2)))
    },
    args = list(
      code = brms::stancode(got),
      data = lapply(list(got = got, want = want), function(x) {
        return(unclass(brms::standata(x)))
      }),
      path = cmdstanr::cmdstan_path(), cargs = cmdstan_compile_args(TRUE)
    )
  )
  expect_gt(abs(diff(lp[, "got"])), 0.1)
  expect_equal(lp[, "got"], lp[, "want"], tolerance = 1e-8)
})

test_that("update() treats a prior on every curve term as a first fit does", {
  skip_on_cran()
  data <- sim(40, 3, primary = "curve")
  # These have the days of `data`, so only the site is new.
  other <- data
  data$site <- rep_len(c("a", "b"), nrow(data))
  other$site <- rep_len(c("a", "b", "d"), nrow(data))
  curve <- brms::bf(mu ~ 1, lroot ~ site * root_day)
  fit <- quiet_fit(data, curve)
  whole <- brms::set_prior("normal(0, 0.1)", class = "b", dpar = "lroot")
  want <- quiet_fit(data, curve, prior = whole)
  once <- refit(fit, NULL, prior = whole)
  expect_same_prior(once, want)
  expect_same_prior(refit(fit, data, prior = whole), want)
  # The prior covers a new site, also when an earlier update gave it.
  expect_error(refit(fit, other), "sited:root_day", fixed = TRUE)
  expect_error(refit(fit, other, prior = sigma_prior), "sited:root_day")
  expect_no_error(refit(fit, other, prior = whole))
  expect_no_error(refit(once, other))
  # A prior on the new terms alone does as well.
  own <- brms::set_prior(
    "normal(0, 0.1)",
    class = "b", coef = c("sited", "sited:root_day"), dpar = "lroot"
  )
  expect_no_error(refit(fit, other, prior = own))
  # A fit without our defaults has none to miss.
  bare <- quiet_fit(data, curve, merge_priors = FALSE)
  want <- quiet_fit(other, curve, merge_priors = FALSE)
  expect_same_prior(refit(bare, other), want)
})

test_that("a refit starts its delays at the prior and formula it uses", {
  skip_on_cran()
  data <- sim(40, 3)
  data$grp <- factor(data$grp)
  latent <- data
  class(latent) <- c("epidist_tree_latent_model", class(data))
  for (model in list(data, latent)) {
    fit <- quiet_fit(model, brms::bf(mu ~ grp))
    starts <- function(...) {
      given <- suppressWarnings(suppressMessages(epidist::epidist_fit_args(
        structure(fit$data, class = class(model)), list(chains = 2, ...),
        family = fit$family, formula = fit$formula
      )))
      return(given$init[[1]])
    }
    # The lower chain starts half a standard deviation below the median.
    expect_equal(starts()$Intercept_sigma, -0.9, tolerance = 0.02)
    new <- starts(prior = sigma_prior)
    expect_equal(new$Intercept_sigma, 0.75, tolerance = 0.02)
    expect_equal(new$Intercept, 0.5, tolerance = 0.02)
    without <- starts(formula. = brms::bf(. ~ ., sigma ~ 0 + grp))
    expect_null(without$Intercept_sigma)
    expect_false(is.null(without$Intercept))
  }
})

test_that("update() keeps to what the algorithm of the fit takes", {
  skip_on_cran()
  latent <- sim(40, 3)
  class(latent) <- c("epidist_tree_latent_model", class(latent))
  for (model in list(sim(40, 3), latent)) {
    first <- function(...) {
      return(suppressWarnings(suppressMessages(epidist::epidist(
        model,
        formula = brms::bf(mu ~ 1), family = brms::lognormal(),
        backend = "rstan", empty = TRUE, ...
      ))))
    }
    given <- function(fit, ...) {
      return(suppressWarnings(suppressMessages(epidist::epidist_fit_args(
        structure(fit$data, class = class(model)), list(...),
        family = fit$family, formula = fit$formula
      ))))
    }
    settings <- c("init", "metric", "control", "adapt_delta")
    fit <- first(algorithm = "meanfield")
    expect_false(any(settings %in% names(given(fit))))
    expect_false(any(settings %in% names(given(fit, newdata = model))))
    # Another algorithm for the refit is used, and leaves the fit's alone.
    expect_true(all(
      c("init", "control") %in% names(given(fit, algorithm = "sampling"))
    ))
    expect_false(any(settings %in% names(given(fit))))
    withr::with_options(list(brms.algorithm = "meanfield"), {
      expect_true("init" %in% names(given(first(algorithm = "sampling"))))
      by_option <- first()
    })
    expect_false(any(settings %in% names(given(by_option))))
  }
})
