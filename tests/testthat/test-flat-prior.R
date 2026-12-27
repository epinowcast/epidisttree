# The message on covariate effects with a flat prior, from `epidist()` with
# a function that takes the place of `brms::brm()`, so nothing is compiled.

flat_data <- function(n = 40, make = as_epidist_tree_model,
                      primary = "uniform") {
  delays <- epidisttree_delays(
    c("onset", "onset"), c("report", "hosp"),
    pathway = list(c("home", "ward"), "ward")
  )
  return(suppressMessages(make(
    toy_flat_linelist(n), delays,
    pathway = "pathway", max_delay = 15, primary = primary,
    obs_date = as.Date("2025-03-01")
  )))
}

toy_flat_linelist <- function(n) {
  onset <- as.Date("2025-01-01") + rep_len(0:29, n)
  ward <- rep_len(c(TRUE, FALSE), n)
  hosp <- onset + 4
  hosp[!ward] <- NA
  return(data.frame(
    pathway = ifelse(ward, "ward", "home"),
    onset = onset, report = onset + 2, hosp = hosp,
    place = rep_len(c("a", "b", "c"), n),
    x = seq(-1, 1, length.out = n),
    level = factor(rep_len(1:3, n), ordered = TRUE)
  ))
}

# The messages of a call with a class, by default those on a flat prior.
flat_messages <- function(expr, class = "epidisttree_flat_prior") {
  said <- new.env()
  withCallingHandlers(expr, message = function(m) {
    if (inherits(m, class)) {
      said$text <- c(said$text, cli::ansi_strip(conditionMessage(m)))
    }
    invokeRestart("muffleMessage")
  })
  return(gsub("\\s+", " ", said$text %||% character(0)))
}

flat_fit <- function(formula, prior = NULL, data = flat_data(), ...) {
  return(flat_messages(epidist::epidist(
    data,
    formula = formula, family = brms::lognormal(), prior = prior,
    fn = function(...) list(), ...
  )))
}

b_prior <- function(dpar, coef = "") {
  return(brms::set_prior("normal(0, 1)", class = "b", coef = coef, dpar = dpar))
}

test_that("one message names every covariate effect with a flat prior", {
  said <- flat_fit(brms::bf(
    mu ~ 1,
    pmiss ~ place * x, perrorhosp ~ x, ppathward ~ x
  ))
  expect_length(said, 1L)
  expect_match(said, "flat", fixed = TRUE)
  expect_match(
    gsub("\"", "", said, fixed = TRUE),
    "`pmiss`: placeb, placeb:x, placec, placec:x, and x",
    fixed = TRUE
  )
  expect_match(said, "`perrorhosp`: \"x\"", fixed = TRUE)
  expect_match(said, "`ppathward`: \"x\"", fixed = TRUE)
  # One example, for the first parameter.
  expect_identical(lengths(regmatches(said, gregexpr("prior(", said,
    fixed = TRUE
  ))), 1L)
})

test_that("the message covers monotonic, smooth and no-intercept effects", {
  expect_match(
    flat_fit(brms::bf(mu ~ 1, pmiss ~ mo(level) + s(x, k = 4))),
    "`pmiss`: \"molevel\" and \"sx_1\"",
    fixed = TRUE
  )
  expect_match(
    flat_fit(brms::bf(mu ~ 1, pmisshosp ~ 0 + place)),
    "`pmisshosp`: \"placea\", \"placeb\", and \"placec\"",
    fixed = TRUE
  )
})

test_that("the message covers the parameters of a non-linear formula", {
  formula <- brms::bf(mu ~ 1) + brms::nlf(pmiss ~ a + slope * x) +
    brms::lf(a ~ 1) + brms::lf(slope ~ place)
  said <- flat_fit(formula)
  expect_match(said, "`slope`: \"Intercept\"", fixed = TRUE)
  expect_match(said, "nlpar = \"a\"", fixed = TRUE)
  prior <- brms::set_prior("normal(0, 1)", class = "b", nlpar = "a") +
    brms::set_prior("normal(0, 1)", class = "b", nlpar = "slope")
  expect_length(flat_fit(formula, prior), 0L)
})

test_that("the message covers the parameters of a non-linear root curve", {
  formula <- brms::bf(mu ~ 1) + brms::nlf(lroot ~ a + slope * root_day) +
    brms::lf(a ~ 0 + place) + brms::lf(slope ~ 1)
  data <- flat_data(primary = "curve")
  said <- flat_fit(formula, data = data)
  expect_match(said, "`slope`: \"Intercept\"", fixed = TRUE)
  expect_match(said, "nlpar = \"a\"", fixed = TRUE)
  expect_match(said, "root curve", fixed = TRUE)
  prior <- brms::set_prior("normal(0, 1)", class = "b", nlpar = "a") +
    brms::set_prior("normal(0, 1)", class = "b", nlpar = "slope")
  expect_length(flat_fit(formula, prior, data = data), 0L)
  # Also when none of its parameters has a covariate.
  line <- brms::bf(mu ~ 1, brms::nlf(lroot ~ a * root_day), a ~ 1)
  said <- flat_fit(line, data = data)
  expect_match(said, "`a`: \"Intercept\"", fixed = TRUE)
})

test_that("a prior on the class or on every coefficient stops the message", {
  formula <- brms::bf(mu ~ 1, pmiss ~ place, perror ~ x)
  both <- b_prior("pmiss") + b_prior("perror")
  expect_length(flat_fit(formula, both), 0L)
  each <- b_prior("pmiss", "placeb") + b_prior("pmiss", "placec") +
    b_prior("perror", "x")
  expect_length(flat_fit(formula, each), 0L)
})

test_that("only the effects without a prior are named", {
  formula <- brms::bf(mu ~ 1, pmiss ~ place, perror ~ x)
  said <- flat_fit(formula, b_prior("pmiss"))
  expect_match(said, "`perror`: \"x\"", fixed = TRUE)
  expect_no_match(said, "pmiss", fixed = TRUE)
  said <- flat_fit(formula, b_prior("perror") + b_prior("pmiss", "placeb"))
  expect_match(said, "`pmiss`: \"placec\"", fixed = TRUE)
  # In brms a class prior with no parameter is for `mu` alone.
  said <- flat_fit(
    brms::bf(mu ~ x, pmiss ~ x),
    brms::set_prior("normal(0, 1)", class = "b")
  )
  expect_match(said, "`pmiss`: \"x\"", fixed = TRUE)
})

test_that("the example in the message sets the prior it is for", {
  formula <- brms::bf(mu ~ 1, pmiss ~ place)
  said <- flat_fit(formula)
  code <- regmatches(
    said,
    regexpr("brms::prior\\(normal\\(0, 1\\).*?\"\\)", said, perl = TRUE)
  )
  expect_length(flat_fit(formula, eval(parse(text = code))), 0L)
})

test_that("intercepts, group effects and delay formulas give no message", {
  expect_length(flat_fit(brms::bf(mu ~ 1)), 0L)
  expect_length(
    flat_fit(brms::bf(mu ~ x, sigma ~ place, muonsethosp ~ x)), 0L
  )
  expect_length(
    flat_fit(brms::bf(mu ~ 1, pmiss ~ 1 + (1 | place), perrorhosp ~ 1)), 0L
  )
})

test_that("priors that are not merged are used as given", {
  formula <- brms::bf(mu ~ 1, pmiss ~ place)
  expect_length(
    flat_fit(formula, b_prior("pmiss"), merge_priors = FALSE), 0L
  )
  expect_length(flat_fit(formula, merge_priors = FALSE), 1L)
})

test_that("the latent model gives the message too", {
  data <- flat_data(make = as_epidist_tree_latent_model)
  formula <- brms::bf(mu ~ 1, pmiss ~ x)
  expect_length(flat_fit(formula, data = data), 1L)
  expect_length(flat_fit(formula, b_prior("pmiss"), data = data), 0L)
})

test_that("epidist_prior() on its own gives no message", {
  data <- flat_data()
  family <- epidist::epidist_family(data, brms::lognormal())
  formula <- epidist::epidist_formula(
    data, family, brms::bf(mu ~ 1, pmiss ~ x)
  )
  data <- epidist::epidist_transform_data_model(data, family, formula)
  expect_length(
    flat_messages(epidist::epidist_prior(data, family, formula, NULL)), 0L
  )
})

test_that("a refit does not repeat the message", {
  data <- flat_data()
  formula <- brms::bf(mu ~ 1, pmiss ~ x)
  family <- epidist::epidist_family(data, brms::lognormal())
  formula <- epidist::epidist_formula(data, family, formula)
  args <- list(newdata = data, prior = brms::empty_prior())
  expect_length(flat_messages(.edt_refit(data, args, family, formula)), 0L)
})

# The messages of a fit on values taken from the name of a pathway.
named_fit <- function(data, formula) {
  return(flat_messages(
    epidist::epidist(
      data,
      formula = formula, family = brms::lognormal(),
      fn = function(...) list()
    ),
    "epidisttree_named_value"
  ))
}

test_that("one message names each value taken from a pathway's name", {
  said <- named_fit(four_data(), brms::bf(mu ~ 0 + outcome))
  expect_length(said, 1L)
  expect_match(
    said, "outcome is \"alive\" for pathway \"community-alive\"",
    fixed = TRUE
  )
  # The other three pathways have a row that gives the value.
  expect_length(gregexpr("for pathway", said, fixed = TRUE)[[1]], 1L)
})

test_that("there is no message when every value is known or none is used", {
  known <- c("died", "lived", NA, NA)
  expect_length(
    named_fit(doubled_data(c(known, known)), brms::bf(mu ~ 0 + outcome)), 0L
  )
  expect_length(named_fit(four_data(), brms::bf(mu ~ 1)), 0L)
})
