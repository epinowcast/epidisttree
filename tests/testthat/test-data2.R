# Group effects with a known covariance matrix, `gr(site, cov = A)`. The models
# are built in the steps of `epidist::epidist()`, with `data2` given to each.
sites <- c("s1", "s2", "s3")
known <- 0.5 + diag(0.5, 3)
dimnames(known) <- list(sites, sites)

site_model <- function(n = 40, seed = 3, latent = FALSE) {
  delays <- epidisttree_delays(
    c("onset", "onset"), c("death", "recovery"),
    pathway = list("died", "recovered")
  )
  sim <- withr::with_seed(seed, simulate_epidisttree(
    n, delays,
    mean = c(4, 6), sd = c(2, 3), pathway_probs = c(0.4, 0.6),
    start = as.Date("2025-01-01"), end = as.Date("2025-02-01")
  ))
  sim$observed$site <- rep_len(sites, nrow(sim$observed))
  model <- suppressMessages(as_epidist_tree_model(
    sim$observed, delays,
    pathway = "pathway", obs_date = as.Date("2025-03-20"), max_delay = 20,
    date_min = as.Date("2025-01-01")
  ))
  if (latent) class(model) <- c("epidist_tree_latent_model", class(model))
  return(model)
}

# `term` is the group effect of a formula, with or without its covariance.
site_formula <- function(on, term) {
  # A matrix of this name can be found from the formula.
  A <- known # nolint: object_name_linter, object_usage_linter.
  rhs <- c(mu = "1", if (on == "lroot") c(lroot = "1 + s(root_day, k = 5)"))
  if (!on %in% names(rhs)) rhs[on] <- "1"
  rhs[on] <- paste(rhs[on], "+", term)
  forms <- lapply(names(rhs), function(dpar) {
    return(stats::as.formula(paste(dpar, "~", rhs[[dpar]])))
  })
  return(do.call(brms::bf, forms))
}

build <- function(model, formula, prior = NULL, data2 = NULL) {
  fam <- epidist::epidist_family(model, brms::lognormal())
  form <- epidist::epidist_formula(model, fam, formula)
  rows <- suppressMessages(
    epidist::epidist_transform_data_model(model, fam, form)
  )
  if (is.null(prior)) {
    prior <- epidist::epidist_prior(rows, fam, form, NULL)
  }
  stanvars <- suppressMessages(epidist::epidist_stancode(
    rows,
    family = fam, formula = form, prior = prior, data2 = data2
  ))
  given <- suppressWarnings(suppressMessages(epidist::epidist_fit_args(
    rows, list(chains = 2, data2 = data2),
    family = fam, formula = form
  )))
  return(list(
    data = rows, family = fam, formula = form, prior = prior,
    stanvars = stanvars, args = given
  ))
}

unsampled <- function(built, data2) {
  fit <- suppressWarnings(brms::brm(
    built$formula,
    data = built$data, family = built$family, prior = built$prior,
    stanvars = built$stanvars, data2 = data2, backend = "rstan", empty = TRUE
  ))
  class(fit) <- c("epidist_fit", class(fit))
  attr(fit, "epidist_model_class") <- class(built$data)
  return(fit)
}

test_that("a known covariance matrix changes no start or setting", {
  skip_on_cran()
  for (latent in c(FALSE, TRUE)) {
    model <- site_model(latent = latent)
    for (on in c("mu", "sigmaonsetrecovery", "lroot", "ppathrecovered")) {
      plain <- build(model, site_formula(on, "(1 | site)"))
      formula <- site_formula(on, "(1 | gr(site, cov = A))")
      got <- build(model, formula, plain$prior, list(A = known))
      expect_identical(got$args$init, plain$args$init)
      expect_identical(got$args$control, plain$args$control)
      expect_identical(got$args$data2, list(A = known))
      expect_identical(
        lapply(got$stanvars, `[[`, "scode"),
        lapply(plain$stanvars, `[[`, "scode")
      )
    }
  }
})

test_that("epidist() fits a known covariance matrix", {
  skip_on_cran()
  for (latent in c(FALSE, TRUE)) {
    model <- site_model(latent = latent)
    for (on in c("mu", "lroot")) {
      fit <- suppressWarnings(suppressMessages(epidist::epidist(
        model,
        formula = site_formula(on, "(1 | gr(site, cov = A))"),
        data2 = list(A = known), backend = "rstan", empty = TRUE
      )))
      expect_equal(
        tcrossprod(brms::standata(fit)$Lcov_1), known,
        ignore_attr = TRUE, tolerance = 1e-8
      )
    }
  }
})

test_that("update() keeps or replaces the known covariance matrix", {
  skip_on_cran()
  other <- diag(3)
  dimnames(other) <- dimnames(known)
  by_site <- "(1 | gr(site, cov = A))"
  for (latent in c(FALSE, TRUE)) {
    first <- site_model(latent = latent)
    new <- site_model(50, 4, latent)
    for (on in c("mu", "lroot")) {
      plain <- build(first, site_formula(on, "(1 | site)"))
      fit <- unsampled(
        build(first, site_formula(on, by_site), plain$prior, list(A = known)),
        list(A = known)
      )
      cov_of <- function(x) {
        return(tcrossprod(brms::standata(x)$Lcov_1))
      }
      expect_equal(cov_of(refit(fit, new)), known, ignore_attr = TRUE)
      changed <- refit(fit, new, data2 = list(A = other))
      expect_equal(cov_of(changed), other, ignore_attr = TRUE)
      expect_equal(cov_of(refit(fit, new)), known, ignore_attr = TRUE)
      sigma <- refit(fit, new, formula. = brms::bf(. ~ ., sigma ~ site))
      expect_equal(cov_of(sigma), known, ignore_attr = TRUE)
    }
  }
})

test_that("update() gives an uncentred intercept its prior with data2", {
  skip_on_cran()
  by_site <- "(1 | gr(site, cov = A))"
  for (latent in c(FALSE, TRUE)) {
    model <- site_model(latent = latent)
    plain <- build(model, site_formula("mu", "(1 | site)"))
    fit <- unsampled(
      build(model, site_formula("mu", by_site), plain$prior, list(A = known)),
      list(A = known)
    )
    changed <- refit(
      fit, model,
      formula. = brms::lf(sigma ~ site, center = FALSE)
    )
    code <- brms::stancode(changed)
    expect_match(code, "normal_lpdf(b_sigma[1] | -0.7, 0.4)", fixed = TRUE)
    expect_no_match(code, "Intercept_sigma |", fixed = TRUE)
  }
})

test_that("other terms can use a matrix in data2", {
  skip_on_cran()
  near <- 1 - diag(3)
  dimnames(near) <- dimnames(known)
  terms <- c("(1 | mm(site, site, cov = A))", "car(A, gr = site)")
  for (latent in c(FALSE, TRUE)) {
    model <- site_model(latent = latent)
    for (on in c("mu", "lroot")) {
      prior <- build(model, site_formula(on, "1"))$prior
      for (term in terms) {
        data2 <- list(A = if (startsWith(term, "car")) near else known)
        got <- build(model, site_formula(on, term), prior, data2)
        fit <- unsampled(got, data2)
        # `brms` keeps the matrix of `car()` as a sparse one.
        expect_identical(as.matrix(fit$data2$A), data2$A)
        expect_identical(as.matrix(refit(fit, model)$data2$A), data2$A)
      }
    }
  }
})

test_that("a root curve keeps the names that are looked up in data2", {
  # A number of the same name is not the matrix in `data2`.
  for (A in list(known, 3)) { # nolint: object_name_linter.
    for (term in c(
      "(1 | gr(site, cov = A))", "(1 | mm(site, site, cov = A))",
      "car(A, gr = site)", "car(gr = site, M = A)"
    )) {
      curve <- brms::bf(mu ~ 1)
      curve$pforms$lroot <- stats::as.formula(paste("lroot ~", term))
      got <- .edt_inline_curve_vars(curve, list(site = "s1"))
      expect_identical(got$pforms$lroot, curve$pforms$lroot)
    }
  }
})

test_that("a matrix elsewhere in a root curve is replaced by its values", {
  knots <- matrix(c(10, 20))
  curve <- brms::bf(mu ~ 1, lroot ~ splines::ns(root_day, knots = knots))
  got <- .edt_inline_curve_vars(curve, list(site = "s1"))
  expect_identical(got$pforms$lroot[[3]]$knots, knots)
  skip_on_cran()
  expect_no_error(build(site_model(), curve))
})

test_that("a number with the name of the covariance matrix is left out", {
  skip_on_cran()
  model <- site_model()
  formula <- site_formula("lroot", "(1 | gr(site, cov = A))")
  prior <- build(model, site_formula("lroot", "(1 | site)"))$prior
  environment(formula$pforms$lroot) <- list2env(list(A = 3))
  expect_no_error(build(model, formula, prior, list(A = known)))
})

test_that("growth priors are found without the data2 of a curve", {
  skip_on_cran()
  model <- site_model()
  plain <- build(model, site_formula("lroot", "(1 | site)"))
  formula <- site_formula("lroot", "(1 | gr(site, cov = A))")
  got <- build(model, formula, plain$prior, list(A = known))
  want <- .edt_growth_priors(plain$data, plain$formula)
  expect_length(want, 1)
  expect_identical(.edt_growth_priors(got$data, got$formula), want)
})
