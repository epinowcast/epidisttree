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
  expect_identical(length(unique(by_site)), 3L)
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
  expect_equal(fit$data$n[counted[at[1]]], 2)
  # One of the two people of the first row is left out.
  expect_equal(sum(fit$data$n - out$n[[1]]), 1)
  expect_equal(out$n[[1]][counted[at[1]]], 1)
  elpd <- first$pointwise[, "elpd_loo"]
  # The last but one is the same as the first, so takes the same value.
  same <- nrow(people) - 1L
  elpd[c(1, same)] <- log_mean(row_values(fit, 1)[, at[1]])
  elpd[5] <- log_mean(row_values(fit, 2)[, at[5]])
  got <- out$value
  expect_equal(got$pointwise[, "elpd_loo"], elpd, tolerance = 1e-8)
  expect_equal(got$pointwise[, "looic"], -2 * elpd, tolerance = 1e-8)
  expect_equal(got$estimates["elpd_loo", "Estimate"], sum(elpd))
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
    with_made_up_refits(brms::kfold(flat, folds = folds)), "perror_sitec"
  )
  # A prior is enough for the fold to be proper.
  with_prior <- flat
  with_prior$prior$prior[
    with_prior$prior$class == "b" & with_prior$prior$dpar == "perror" &
      with_prior$prior$coef == ""
  ] <- "normal(0, 1)"
  out <- with_made_up_refits(brms::kfold(with_prior, folds = folds))
  expect_length(out$n, 2)
  # Without the level that the others are compared with, the intercept has a
  # prior but two effects have only their difference.
  first <- ifelse(people$site == "a", 1, 2)
  expect_length(
    with_made_up_refits(brms::kfold(flat, folds = first))$n, 2
  )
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
  expect_identical(names(which(!same)), "vreal1")
})
