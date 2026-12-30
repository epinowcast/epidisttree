# `kfold()` and `reloo()` leave out people by lowering the counts of their
# rows. The refits here are made up, so nothing is compiled or sampled.

skip_if_not_installed("loo")
skip_if_not_installed("rstan")

# Records the counts of each refit and gives it draws of its own.
with_made_up_refits <- function(code) {
  seen <- new.env()
  seen$n <- list()
  testthat::local_mocked_bindings(
    .edt_refit_counts = function(x, n, ...) {
      seen$n <- c(seen$n, list(n))
      x$data$n <- n
      return(add_made_up_draws(x, seed = 100 + length(seen$n)))
    }
  )
  withr::local_options(epidisttree.stan_log_lik = FALSE)
  value <- suppressWarnings(suppressMessages(code))
  return(list(value = value, n = seen$n))
}

# The first two people are the same as the last two, so they share rows.
fold_people <- function(primary = "uniform") {
  people <- open_sim(25, 3, primary)
  people <- people[c(seq_len(nrow(people)), 1, 2), ]
  people$edt_unit <- seq_len(nrow(people))
  people$site <- rep_len(c("a", "b", "c"), nrow(people))
  people$site[nrow(people) - 1:0] <- people$site[1:2]
  return(people)
}

log_mean <- function(x) log(mean(exp(x)))

# The log-likelihood of one person of each row in a refit.
row_values <- function(fit, k) {
  withr::local_options(epidisttree.stan_log_lik = FALSE)
  fit <- add_made_up_draws(fit, seed = 100 + k)
  fit$data$n <- pmin(fit$data$n, 1)
  return(suppressMessages(brms::log_lik(fit)))
}

test_that("a fold lowers the counts of its people and predicts them", {
  people <- fold_people()
  models <- list(
    merged = made_up_fit(people),
    pathway = made_up_fit(people, brms::bf(mu ~ outcome)),
    curve = made_up_fit(fold_people("curve")),
    latent = made_up_fit(structure(
      people,
      class = c("epidist_tree_latent_model", class(people))
    ))
  )
  folds <- rep_len(1:3, nrow(people))
  for (name in names(models)) {
    fit <- models[[name]]
    at <- .edt_fit_people(fit)$row
    counted <- which(fit$data$n > 0)
    out <- with_made_up_refits(brms::kfold(fit, folds = folds))
    expect_length(out$n, 3)
    want <- numeric(nrow(people))
    for (k in 1:3) {
      # The rows stay as they are, and only the counts of people fall.
      n <- fit$data$n
      n[counted] <- tabulate(at[folds != k], length(counted))
      expect_equal(out$n[[k]], n, label = name)
      left_out <- which(folds == k)
      want[left_out] <- apply(
        row_values(fit, k)[, at[left_out]], 2, log_mean
      )
    }
    got <- out$value
    expect_s3_class(got, c("kfold", "loo"), exact = TRUE)
    expect_equal(
      unname(got$pointwise[, "elpd_kfold"]), want,
      tolerance = 1e-8, label = name
    )
    expect_equal(
      got$estimates["elpd_kfold", ],
      c(Estimate = sum(want), SE = sqrt(length(want) * stats::var(want))),
      tolerance = 1e-8, label = name
    )
  }
})

test_that("folds are made as the arguments say", {
  fit <- made_up_fit(fold_people(), brms::bf(mu ~ 1, perror ~ (1 | site)))
  site <- fit$data$site[fit$data$n > 0][.edt_fit_people(fit)$row]
  n_people <- length(site)
  fold <- function(...) {
    withr::local_seed(1)
    return(.edt_folds(fit, .edt_fit_people(fit), ...))
  }
  random <- fold(K = 4)
  expect_setequal(random, 1:4)
  expect_lte(diff(range(table(random))), 1)
  by_site <- fold(group = "site")
  expect_length(unique(by_site), 3)
  expect_identical(nrow(unique(data.frame(by_site, site))), 3L)
  grouped <- fold(K = 2, folds = "grouped", group = "site")
  expect_identical(nrow(unique(data.frame(grouped, site))), 3L)
  stratified <- fold(K = 2, folds = "stratified", group = "site")
  expect_true(all(table(stratified, site) > 0))
  # The same people are left out one at a time, so they share a fold's refit.
  expect_identical(fold(folds = "loo"), seq_len(n_people))
  expect_identical(fold(folds = "loo", group = "site"), by_site)
  expect_identical(fold(folds = rep_len(1:2, n_people)), rep_len(1:2, n_people))
  expect_error(fold(folds = 1:2), "one for each of the")
  expect_error(fold(K = 1), "K")
  expect_error(fold(K = n_people + 1), "K")
  expect_error(fold(group = "ward"), "ward")
  expect_error(fold(folds = "stratified"), "group")
})

test_that("leaving out the same counts refits once", {
  people <- fold_people()
  fit <- made_up_fit(people)
  out <- with_made_up_refits(brms::kfold(fit, folds = "loo"))
  expect_length(out$n, sum(fit$data$n > 0))
  expect_identical(nrow(out$value$pointwise), nrow(people))
})

test_that("Ksub, joint and save_fits work as for other fits", {
  people <- fold_people()
  fit <- made_up_fit(people, brms::bf(mu ~ 1, perror ~ (1 | site)))
  folds <- rep_len(1:3, nrow(people))
  every <- with_made_up_refits(
    brms::kfold(fit, folds = folds, save_fits = TRUE)
  )$value
  some <- with_made_up_refits(
    brms::kfold(fit, folds = folds, Ksub = as.array(1L))
  )
  expect_length(some$n, 1)
  expect_equal(
    some$value$pointwise, every$pointwise[folds == 1, , drop = FALSE],
    tolerance = 1e-8
  )
  at <- .edt_fit_people(fit)$row
  joint <- with_made_up_refits(
    brms::kfold(fit, folds = folds, joint = "fold")
  )$value
  want <- vapply(1:3, function(k) {
    return(log_mean(rowSums(row_values(fit, k)[, at[folds == k]])))
  }, numeric(1))
  expect_equal(
    unname(joint$pointwise[, "elpd_kfold"]), want,
    tolerance = 1e-8
  )
  expect_identical(dim(every$fits), c(3L, 3L))
  expect_identical(every$fits[[2, "omitted"]], which(folds == 2))
  expect_s3_class(every$fits[[2, "fit"]], "brmsfit")
  expect_null(joint$fits)
})

test_that("two models compare by person and use the same folds", {
  # The effect of the outcome has a flat prior, so a refit without anyone who
  # died, or anyone who lived, stops. The folds of this seed keep both.
  withr::local_seed(1)
  people <- fold_people()
  a <- made_up_fit(people)
  b <- made_up_fit(people, brms::bf(mu ~ outcome), seed = 2)
  out <- with_made_up_refits(brms::kfold(a, b, K = 3))
  expect_length(out$n, 6)
  each <- lapply(1:2, function(i) out$value$loos[[i]]$pointwise[, 1])
  diff <- each[[1]] - each[[2]]
  expect_equal(
    max(out$value$diffs[, "se_diff"]),
    sqrt(length(diff) * stats::var(diff)),
    tolerance = 1e-8
  )
  left <- lapply(1:2, function(i) attr(out$value$loos[[i]], "folds"))
  expect_identical(left[[1]], left[[2]])
})

test_that("reloo() refits without one person and takes the new value", {
  people <- fold_people()
  fit <- made_up_fit(people)
  withr::local_options(epidisttree.stan_log_lik = FALSE)
  first <- suppressWarnings(loo::loo(fit))
  first$diagnostics$pareto_k[] <- 0
  first$diagnostics$pareto_k[c(1, 5)] <- 1
  out <- with_made_up_refits(brms::reloo(fit, loo = first))
  at <- .edt_fit_people(fit)$row
  counted <- which(fit$data$n > 0)
  expect_length(out$n, 2)
  expect_identical(fit$data$n[counted[at[1]]], 2)
  # One of the two people of the first row is left out.
  expect_identical(sum(fit$data$n - out$n[[1]]), 1)
  expect_identical(out$n[[1]][counted[at[1]]], 1)
  elpd <- first$pointwise[, "elpd_loo"]
  # The last but one is the same as the first, so takes the same value.
  same <- nrow(people) - 1L
  elpd[c(1, same)] <- log_mean(row_values(fit, 1)[, at[1]])
  elpd[5] <- log_mean(row_values(fit, 2)[, at[5]])
  got <- out$value
  expect_equal(got$pointwise[, "elpd_loo"], elpd, tolerance = 1e-8)
  expect_equal(got$pointwise[, "looic"], -2 * elpd, tolerance = 1e-8)
  expect_equal(
    got$estimates["elpd_loo", "Estimate"], sum(elpd),
    tolerance = 1e-8
  )
  expect_true(all(loo::pareto_k_values(got) == 0))
  expect_s3_class(got, "loo")
  expect_no_warning(loo::loo_compare(got, first))
  # With nothing to refit the object is the same.
  first$diagnostics$pareto_k[] <- 0
  same <- with_made_up_refits(brms::reloo(fit, loo = first))
  expect_length(same$n, 0)
  expect_identical(same$value, first)
})

test_that("a fold that leaves a coefficient without data stops and names it", {
  people <- fold_people()
  folds <- ifelse(people$site == "c", 1, 2)
  flat <- made_up_fit(people, brms::bf(mu ~ 1, perror ~ site))
  expect_error(
    with_made_up_refits(brms::kfold(flat, folds = folds)),
    "perror_sitec.*flat prior"
  )
  # A prior on the coefficient is enough.
  with_prior <- flat
  with_prior$prior$prior[
    with_prior$prior$class == "b" & with_prior$prior$dpar == "perror" &
      !nzchar(with_prior$prior$coef)
  ] <- "normal(0, 1)"
  out <- with_made_up_refits(brms::kfold(with_prior, folds = folds))
  expect_length(out$n, 2)
  # Without the level that the others are compared with, neither effect has
  # data of its own.
  first <- ifelse(people$site == "a", 1, 2)
  expect_error(
    with_made_up_refits(brms::kfold(flat, folds = first)), "perror_siteb"
  )
})

test_that("the error is true whichever group a fold takes", {
  withr::local_seed(1)
  people <- fold_people()
  people$sex <- rep_len(c("f", "m"), nrow(people))
  people$sex[nrow(people) - 1:0] <- people$sex[1:2]
  fit <- made_up_fit(people, brms::bf(mu ~ sex))
  # Women are the group that men are compared with.
  told <- lapply(c("f", "m"), function(taken) {
    folds <- ifelse(people$sex == taken, 1, 2)
    folds[which(folds == 2)[1:4]] <- 3
    err <- expect_error(
      with_made_up_refits(brms::kfold(fit, folds = folds))
    )
    return(gsub("\\s+", " ", conditionMessage(err)))
  })
  expect_identical(told[[1]], told[[2]])
  expect_match(told[[1]], "1 refit could not estimate \"sexm\" from the people")
  expect_match(told[[1]], "It has a flat prior")
  expect_match(told[[1]], "Set a prior on it, or use folds")
  expect_match(told[[1]], "different values")
})

test_that("a fold that leaves a special term without data stops", {
  withr::local_package("brms", warn.conflicts = FALSE, verbose = FALSE)
  people <- fold_people()
  people$ord <- match(people$site, c("a", "b", "c"))
  people$age <- people$edt_d1 %% 7 + 1
  people$sex <- rep_len(c("f", "f", "m", "m"), nrow(people))
  same <- nrow(people) - 1:0
  people$sex[same] <- people$sex[1:2]
  # A fold keeps only the lowest level, where the effect is multiplied by 0.
  lowest <- ifelse(people$ord == 1, 1, 2)
  # Each fold keeps some people with every value.
  mixed <- rep_len(rep(1:2, each = 12), nrow(people))
  refits <- function(fit, folds) {
    return(length(with_made_up_refits(brms::kfold(fit, folds = folds))$n))
  }
  formulas <- list(
    moord = brms::bf(mu ~ mo(ord)),
    `moord:age` = brms::bf(mu ~ mo(ord) * age),
    `moord:sexm` = brms::bf(mu ~ mo(ord) * sex),
    perror_moord = brms::bf(mu ~ 1, perror ~ mo(ord)),
    b_moord = brms::bf(mu ~ a + b, a ~ 1, b ~ mo(ord), nl = TRUE)
  )
  fits <- lapply(formulas, function(f) made_up_fit(people, f))
  for (coef in names(fits)) {
    expect_error(refits(fits[[coef]], lowest), coef, label = coef)
    expect_identical(refits(fits[[coef]], mixed), 2L, label = coef)
  }
  # An effect whose part of the predictor cannot be worked out is named.
  local_mocked_bindings(.edt_special_column = function(...) NULL)
  expect_error(
    refits(fits$perror_moord, mixed), "Cannot tell.*perror_moord"
  )
  # With a prior neither matters.
  fit <- fits$moord
  fit$prior$prior[fit$prior$class == "b" & !nzchar(fit$prior$coef)] <-
    "normal(0, 1)"
  expect_identical(refits(fit, lowest), 2L)
})

test_that("a term of me() needs data, whether its values are kept or not", {
  withr::local_seed(1)
  withr::local_package("brms", warn.conflicts = FALSE, verbose = FALSE)
  people <- fold_people()
  people$ord <- match(people$site, c("a", "b", "c"))
  people$age <- people$edt_d1 %% 7 + 1
  people$se <- 0.1
  people$sex <- rep_len(c("f", "f", "m", "m"), nrow(people))
  same <- nrow(people) - 1:0
  people$sex[same] <- people$sex[1:2]
  mixed <- rep_len(rep(1:2, each = 12), nrow(people))
  lowest <- ifelse(people$ord == 1, 1, 2)
  women <- ifelse(people$sex == "f", 1, 2)
  refits <- function(fit, folds) {
    return(length(with_made_up_refits(brms::kfold(fit, folds = folds))$n))
  }
  # A fit does not keep the values by default, and brms draws them in each
  # call.
  forget <- function(fit) {
    fit$fit@sim$samples <- lapply(fit$fit@sim$samples, function(draws) {
      return(draws[!startsWith(names(draws), "Xme_")])
    })
    return(fit)
  }
  formulas <- list(
    brms::bf(mu ~ me(age, se) * sex),
    brms::bf(mu ~ 1, perror ~ me(age, se) * sex),
    brms::bf(mu ~ a + b, a ~ 1, b ~ me(age, se) * sex, nl = TRUE)
  )
  names(formulas) <- paste0(c("", "perror_", "b_"), "meagese:sexm")
  for (coef in names(formulas)) {
    fit <- made_up_fit(people, formulas[[coef]])
    for (one in list(fit, forget(fit))) {
      expect_identical(refits(one, mixed), 2L, label = coef)
      expect_error(refits(one, women), coef, label = coef)
    }
  }
  fit <- made_up_fit(people, brms::bf(mu ~ mo(ord) + me(age, se)))
  for (one in list(fit, forget(fit))) {
    expect_identical(refits(one, mixed), 2L)
    expect_error(refits(one, lowest), "moord")
  }
})

test_that("the check leaves the user's random numbers as they were", {
  people <- fold_people()
  people$ord <- match(people$site, c("a", "b", "c"))
  fit <- made_up_fit(people, brms::bf(mu ~ mo(ord)))
  withr::local_seed(3)
  before <- .Random.seed
  column <- .edt_special_column(fit, "moord", "", "")
  expect_identical(.Random.seed, before)
  expect_identical(unique(column[fit$data$ord == 1]), 0)
  expect_true(all(column[fit$data$ord > 1] != 0))
  # A session that has not used random numbers yet stays that way.
  rm(".Random.seed", envir = globalenv())
  .edt_special_column(fit, "moord", "", "")
  expect_false(exists(".Random.seed", globalenv(), inherits = FALSE))
})

test_that("a fold that leaves a pathway without data stops and names it", {
  people <- fold_people()
  fit <- made_up_fit(people, brms::bf(mu ~ 0 + outcome))
  known <- !is.na(people$outcome) & people$outcome == people$outcome[
    !is.na(people$outcome)
  ][1]
  expect_error(
    with_made_up_refits(brms::kfold(fit, folds = ifelse(known, 1, 2))),
    "outcome"
  )
})

test_that("arguments that are not supported stop", {
  fit <- made_up_fit(fold_people())
  expect_error(brms::kfold(fit, future_args = list()), "future_args")
  expect_error(brms::reloo(fit, future_args = list()), "future_args")
  expect_error(brms::kfold(fit, newdata = fit$data), "newdata")
  expect_error(brms::reloo(fit, newdata = fit$data), "newdata")
})

test_that("only the counts of the Stan data change in a refit", {
  people <- fold_people("curve")
  fit <- made_up_fit(people, brms::bf(mu ~ outcome))
  n <- fit$data$n
  n[which(n > 0)[1:5]] <- 0
  parts <- lapply(list(fit$data$n, n), function(counts) {
    rows <- fit$data
    rows$n <- counts
    return(brms::make_standata(
      fit$formula,
      data = rows, family = fit$family, stanvars = fit$stanvars
    ))
  })
  same <- vapply(names(parts[[1]]), function(name) {
    return(isTRUE(all.equal(parts[[1]][[name]], parts[[2]][[name]])))
  }, logical(1))
  expect_named(which(!same), "vreal1")
})

test_that("a fold can leave out every person of a root curve", {
  marginal <- fold_people("curve")
  latent <- structure(
    marginal,
    class = c("epidist_tree_latent_model", class(marginal))
  )
  curve <- brms::bf(mu ~ 1, lroot ~ site * root_day)
  growth <- function(stanvars) {
    found <- stanvars[startsWith(names(stanvars), "edt_growth_")]
    return(lapply(found, `[[`, "sdata"))
  }
  for (people in list(marginal, latent)) {
    fit <- made_up_fit(people, curve)
    rows <- fit$data
    rows$n[rows$n > 0 & rows$site == "a"] <- 0
    # The terms of the curve have the growth prior, so they need no data.
    expect_no_error(.edt_check_informed(fit, list(rows$n)))
    flat <- fit
    flat$prior$prior[
      flat$prior$dpar == "lroot" & flat$prior$class == "b"
    ] <- ""
    expect_error(.edt_check_informed(flat, list(rows$n)), "lroot_root_day")
    # A refit is given the Stan data of the fit and does not rebuild them.
    args <- suppressWarnings(suppressMessages(epidist::epidist_fit_args(
      structure(fit$data, class = class(people)),
      list(newdata = rows, stanvars = fit$stanvars, chains = 2),
      family = fit$family, formula = fit$formula
    )))
    # A standard deviation and the weights of its mean for each of five.
    expect_length(growth(fit$stanvars), 10)
    expect_identical(growth(args$stanvars), growth(fit$stanvars))
  }
})
