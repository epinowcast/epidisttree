# The printed formula of a fit leaves out what the package adds to it. The
# fits are empty, so nothing is compiled.

summary_fit <- function(formula = mu ~ 1, primary = "uniform",
                        as_model = as_epidist_tree_model, prior = NULL) {
  ll <- data.frame(
    onset = as.Date("2025-01-01") + c(0:7, NA),
    report = as.Date("2025-01-03") + c(0:7, 4),
    hosp = as.Date("2025-01-04") + c(NA, 1:8),
    age = c(1:8, 3) / 10,
    site = rep(c("a", "b", "c"), 3),
    stringsAsFactors = FALSE
  )
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  return(suppressWarnings(suppressMessages(epidist::epidist(
    as_model(ll, delays, primary = primary, max_delay = 6),
    formula = formula, family = brms::lognormal(), prior = prior,
    empty = TRUE
  ))))
}

# Gives an empty fit draws of the parameters `brms` saves, with each fixed
# one constant as in a sampled fit.
with_draws <- function(fit, estimated, fixed) {
  skip_if_not_installed("rstan")
  draw <- function() {
    return(withr::with_seed(1, c(
      lapply(stats::setNames(nm = estimated), function(p) stats::rnorm(20)),
      lapply(fixed, rep, 20)
    )))
  }
  samples <- draw()
  attr(samples, "args") <- list(control = list(adapt_delta = 0.8))
  attr(samples, "sampler_params") <- list(divergent__ = rep(0, 20))
  pars <- names(samples)
  fit$fit <- methods::new(
    methods::getClass("stanfit", where = asNamespace("rstan")),
    model_name = "tree", mode = 0L,
    sim = list(
      samples = list(samples), chains = 1L, iter = 20L, warmup = 0L,
      thin = 1L, n_save = 20L, warmup2 = 0L, permutation = list(1:20),
      pars_oi = pars, fnames_oi = pars,
      dims_oi = stats::setNames(rep(list(integer(0)), length(pars)), pars)
    ),
    stan_args = list(list(method = "sampling", algorithm = "NUTS"))
  )
  return(fit)
}

# The lines of the formula, from "Formula:" to "Data:", without indents.
formula_lines <- function(x) {
  out <- utils::capture.output(print(x))
  from <- grep("^Formula: ", out)
  to <- grep("^ *Data: ", out)
  return(trimws(sub("^Formula: ", "", out[from:(to - 1)])))
}

offset_names <- c(
  "perroronset", "perrorreport", "perrorhosp",
  "pmissonset", "pmissreport", "pmisshosp"
)

test_that("summary() leaves out the parameters the package fixes", {
  for (as_model in list(as_epidist_tree_model, as_epidist_tree_latent_model)) {
    fit <- summary_fit(as_model = as_model)
    lines <- formula_lines(summary(fit))
    expect_false(any(grepl(" = ", lines, fixed = TRUE)))
    expect_identical(lines[1], "y | vreal(n) + vint(...) ~ 1")
    expect_true(all(c("perror ~ 1", "pmiss ~ 1", "sigma ~ 1") %in% lines))
    expect_identical(formula_lines(fit), lines)
  }
})

test_that("summary() prints the values the user fixes", {
  fit <- summary_fit(brms::bf(mu ~ 1, perrorhosp = 0, pmissonset = 0.5))
  lines <- formula_lines(summary(fit))
  expect_setequal(
    grep(" = ", lines, fixed = TRUE, value = TRUE),
    c("perrorhosp = 0", "pmissonset = 0.5")
  )
})

test_that("summary() prints covariates, smooths and random effects", {
  fit <- summary_fit(
    brms::bf(mu ~ age + (1 | site), perror ~ s(age, k = 3), pmisshosp ~ age),
    primary = "curve"
  )
  lines <- formula_lines(summary(fit))
  expect_identical(lines[1], "y | vreal(n) + vint(...) ~ age + (1 | site)")
  expect_true(all(
    c("perror ~ s(age, k = 3)", "pmisshosp ~ age") %in% lines
  ))
  expect_true(any(startsWith(lines, "lroot ~ s(root_day")))
  expect_false(any(grepl("^[a-z]+ = ", lines)))
})

test_that("summary() leaves out the rows of what the package fixes", {
  # The fits below hold the draws of a few parameters only.
  local_mocked_bindings(epidisttree_check_fit = function(object) NULL)
  zero <- stats::setNames(as.list(rep(0, 6)), offset_names)
  estimated <- c("b_Intercept", "b_perror_Intercept", "b_pmiss_Intercept")
  summarise <- function(fit, fixed) {
    return(suppressWarnings(summary(with_draws(fit, estimated, fixed))))
  }
  latent <- summary_fit(as_model = as_epidist_tree_latent_model)
  latent <- summarise(latent, zero)
  expect_identical(nrow(latent$spec_pars), 0L)
  out <- summarise(summary_fit(), zero)
  expect_identical(nrow(out$spec_pars), 0L)
  expect_identical(
    rownames(out$fixed), c("Intercept", "perror_Intercept", "pmiss_Intercept")
  )
  printed <- utils::capture.output(print(out))
  expect_false(any(grepl("Further Distributional", printed, fixed = TRUE)))
  expect_false(any(grepl("perroronset", printed, fixed = TRUE)))

  # Values the user fixes keep their rows.
  user <- summary_fit(brms::bf(mu ~ 1, perrorhosp = 0, pmissonset = 0.5))
  zero$pmissonset <- 0.5
  out <- summarise(user, zero)
  expect_setequal(rownames(out$spec_pars), c("perrorhosp", "pmissonset"))
})

test_that("summary() leaves out the root curve's level unless given a prior", {
  # The fits below hold the draws of a few parameters only.
  local_mocked_bindings(epidisttree_check_fit = function(object) NULL)
  rows <- function(prior = NULL) {
    fit <- summary_fit(primary = "curve", prior = prior)
    fit <- with_draws(fit, "b_Intercept", list(b_lroot_Intercept = 0))
    return(rownames(suppressWarnings(summary(fit))$fixed))
  }
  expect_identical(rows(), "Intercept")
  lroot_prior <- function(prior) {
    return(brms::prior_string(prior, class = "Intercept", dpar = "lroot"))
  }
  both <- c("Intercept", "lroot_Intercept")
  expect_setequal(rows(lroot_prior("normal(0, 1)")), both)
  expect_setequal(rows(lroot_prior("constant(0)")), both)
})

test_that("summary() leaves out terms fixed as they only move a level", {
  prior <- brms::set_prior(
    "constant(0)",
    class = "b", coef = c("siteb", "sitec"), dpar = "lroot"
  )
  expect_identical(.edt_fixed_terms(prior), character(0))
  prior$source <- c("model", "user")
  expect_identical(.edt_fixed_terms(prior), "lroot_siteb")
  # The intercept of a formula with `center = FALSE` is a coefficient.
  prior$coef[1] <- "Intercept"
  expect_identical(.edt_fixed_terms(prior), "lroot_Intercept")
})

test_that("summary() leaves the formula of the fit as brms has it", {
  fit <- summary_fit()
  expect_s3_class(fit$formula, c("brmsformula", "bform"), exact = TRUE)
  expect_true(all(offset_names %in% names(fit$formula$pfix)))
  out <- summary(fit)
  expect_s3_class(out$formula, "brmsformula")
  expect_identical(out$formula$pfix, fit$formula$pfix)
  expect_identical(out$formula$formula, fit$formula$formula)
})

test_that("summary() prints the same for a saved fit", {
  fit <- summary_fit(brms::bf(mu ~ 1, perrorhosp = 0))
  file <- withr::local_tempfile(fileext = ".rds")
  saveRDS(fit, file)
  expect_identical(formula_lines(readRDS(file)), formula_lines(fit))
})

test_that("summary() of another epidist model is unchanged", {
  fit <- summary_fit()
  attr(fit, "epidist_model_class") <- "epidist_marginal_model"
  brms_summary <- utils::getS3method("summary", "brmsfit")
  expect_identical(summary(fit), brms_summary(fit))
})

test_that("summary() warns once when a chain treats every date as wrong", {
  zero <- stats::setNames(as.list(rep(0, 6)), offset_names)
  estimated <- c(
    "b_Intercept", "b_sigma_Intercept", "b_muonsethosp_Intercept",
    "b_sigmaonsethosp_Intercept", "b_pmiss_Intercept"
  )
  caught <- function(fit) {
    warned <- testthat::capture_warnings(summary(fit))
    return(sum(grepl("Error probability above", warned, fixed = TRUE)))
  }
  for (as_model in list(as_epidist_tree_model, as_epidist_tree_latent_model)) {
    fit <- summary_fit(as_model = as_model)
    at <- function(perror) {
      return(with_draws(fit, estimated, c(zero, b_perror_Intercept = perror)))
    }
    expect_identical(caught(at(4)), 1L)
    expect_identical(caught(at(-3)), 0L)
  }
})

test_that("summary() does not check a fit without draws", {
  local_mocked_bindings(
    epidisttree_check_fit = function(object) stop("check ran", call. = FALSE)
  )
  expect_no_warning(summary(summary_fit()))
})

test_that("summary() still returns when the check fails", {
  fit <- summary_fit()
  local_mocked_bindings(
    epidisttree_check_fit = function(object) stop("no draws", call. = FALSE)
  )
  estimated <- c(
    "b_Intercept", "b_sigma_Intercept", "b_muonsethosp_Intercept",
    "b_sigmaonsethosp_Intercept", "b_pmiss_Intercept"
  )
  zero <- stats::setNames(as.list(rep(0, 6)), offset_names)
  drawn <- with_draws(fit, estimated, c(zero, b_perror_Intercept = -3))
  warned <- testthat::capture_warnings({
    out <- summary(drawn)
  })
  expect_match(warned, "could not be checked", all = FALSE)
  expect_s3_class(out, "brmssummary")
})
