test_that("log_lik with pathway covariates in any term matches Stan", {
  skip_on_cran()
  skip_if_no_cmdstan()
  data <- open_sim(40, 5)
  expect_true(attr(data, "edt_open"))
  formulas <- list(
    smooth = brms::bf(mu ~ s(age, by = outcome, k = 3), ppathdead ~ 1),
    group = brms::bf(mu ~ (1 | outcome), pmisshosp ~ outcome),
    interaction = brms::bf(mu ~ age * outcome, perrordeath ~ pathway),
    gp = brms::bf(mu ~ gp(age, by = outcome, k = 5, c = 5 / 4)),
    slope = brms::bf(mu ~ (age | outcome)),
    crossed = brms::bf(mu ~ (1 | grp:outcome), ppathdead ~ 1),
    delay_group = brms::bf(mu ~ outcome + (1 | grp), sigma ~ (1 | outcome)),
    monotonic = brms::bf(mu ~ mo(as.ordered(grp)) * outcome)
  )
  for (term in names(formulas)) {
    res <- loglik_and_lpmf(data, formulas[[term]])
    # Each individual has a row for each pathway.
    expect_identical(nrow(res$tdata), 2L * sum(res$tdata$n > 0), label = term)
    expect_equal(res$ll, res$lp, tolerance = 1e-8, label = term)
  }
})

test_that("rows per pathway fit without threading, with a message", {
  data <- covariate_data()
  thr <- brms::threading(2)
  fam <- epidist::epidist_family(data, family = brms::lognormal())
  args_for <- function(formula) {
    form <- epidist::epidist_formula(data, fam, formula)
    tdata <- transform_with(data, formula)
    return(epidist::epidist_fit_args(
      tdata, list(threads = thr, init = 0),
      family = fam, formula = form
    ))
  }
  expect_message(args_for(brms::bf(mu ~ outcome)), "without threading")
  args <- suppressMessages(args_for(brms::bf(mu ~ outcome)))
  expect_null(args$threads)
  expect_identical(args$init, 0)
  # Without rows per pathway threading is kept.
  expect_identical(args_for(brms::bf(mu ~ 1))$threads, thr)
})

test_that("predicted draws of an open row sample each draw's pathway", {
  data <- open_prep_data()
  ndraws <- 400
  idx <- data.frame(
    .chain = 1L, .iteration = seq_len(ndraws), .draw = seq_len(ndraws)
  )
  draws_with <- function(ppath) {
    prep <- mock_prep(data, open_dpars(data, ndraws, rep(ppath, ndraws)))
    withr::local_seed(3)
    out <- .edt_predicted_draws(prep, data, idx)
    return(out[out$.row == 3, ])
  }
  dead <- draws_with(20)
  alive <- draws_with(-20)
  # Each replicate takes one pathway, and has every event of the possible
  # pathways, with no date for events not on its pathway.
  expect_setequal(dead$event, c("onset", "hosp", "death", "discharge"))
  expect_true(all(dead$pathway == "dead"))
  expect_true(all(alive$pathway == "alive"))
  expect_true(all(is.na(dead$.prediction[dead$event == "discharge"])))
  expect_true(all(is.na(alive$.prediction[alive$event == "death"])))
  # Even odds give both pathways.
  even <- draws_with(0)
  expect_setequal(unique(even$pathway), c("alive", "dead"))
  per_draw <- tapply(even$pathway, even$.draw, function(x) length(unique(x)))
  expect_true(all(per_draw == 1L))
})

test_that("rows per pathway are not read as days of the root curve", {
  ll <- open_linelist()
  ll$pathway <- list("dead", "alive", c("alive", "dead"), c("alive", "dead"))
  ll$outcome <- c("died", "lived", NA, NA)
  data <- as_epidist_tree_model(
    ll, open_delays(),
    pathway = "pathway", obs_date = as.Date("2025-01-25"),
    max_delay = 12, primary = "curve"
  )
  sd <- suppressMessages(epidist::epidist(
    data,
    formula = brms::bf(mu ~ outcome, lroot ~ s(root_day, k = 3)),
    fn = brms::make_standata
  ))
  expect_length(sd$edt_grid, sd$edt_W)
  # The grid rows are the days of the root window, in order.
  tdata <- transform_with(
    data, brms::bf(mu ~ outcome, lroot ~ s(root_day, k = 3))
  )
  expect_true(all(tdata$n[sd$edt_grid] == 0 & tdata$edt_unit[sd$edt_grid] == 0))
})

test_that("open pathways combine with a root curve per group", {
  skip_on_cran()
  skip_if_no_cmdstan()
  data <- open_sim(40, 7, primary = "curve")
  data$grp <- factor(data$grp)
  formula <- brms::bf(
    mu ~ outcome, ppathdead ~ 1, lroot ~ s(root_day, by = grp, k = 4)
  )
  res <- loglik_and_lpmf(data, formula)
  # Two curves, and each individual has a row for each pathway.
  expect_length(unique(res$tdata$edt_curve), 2L)
  expect_identical(
    sum(res$tdata$n == 0 & res$tdata$edt_unit > 0), sum(res$tdata$n > 0)
  )
  expect_equal(res$ll, res$lp, tolerance = 1e-8)
})

test_that("pmiss is estimated with open rows when nothing is censored", {
  data <- uncensored_data(
    list("dead", "alive", c("alive", "dead"), c("alive", "dead"))
  )
  tdata <- transform_with(data, brms::bf(mu ~ 1))
  expect_false("pmiss" %in% names(.edt_fixed(tdata)))
  # The open row leaves death unrecorded only if it died, so pmiss moves
  # the weight of each of its pathways.
  i <- which(
    bitwAnd(tdata$edt_paths, tdata$edt_paths - 1L) > 0 &
      tdata$edt_d1 != .edt_missing_date
  )[1]
  weights <- function(pm) {
    lw <- log(c(0.5, 0.5)) + uncensored_pieces(tdata, i, pm)$loglik
    return(exp(lw - max(lw)) / sum(exp(lw - max(lw))))
  }
  expect_gt(max(abs(weights(0.2) - weights(0.6))), 0.05)
})

test_that("naming a pathway probability estimates pmiss when nothing is censored", { # nolint: line_length_linter.
  data <- uncensored_data(list("dead", "alive", "alive", "dead"))
  expect_false(attr(data, "edt_open"))
  named <- transform_with(data, brms::bf(mu ~ 1, ppathdead ~ 1))
  expect_false("pmiss" %in% names(.edt_fixed(named)))
  # A known row is still normalised over every pathway, and the pathways
  # differ in length, so pmiss moves how the data weigh P(dead).
  i <- which(named$edt_pathway == 1L & named$n > 0)[1]
  ratio <- function(pm) {
    pieces <- uncensored_pieces(named, i, pm)
    ll <- function(p) {
      lpp <- log(c(1 - p, p))
      return(lpp[1] + pieces$loglik[1] - log(sum(exp(lpp + pieces$lnorm))))
    }
    return(ll(0.3) - ll(0.6))
  }
  expect_gt(abs(ratio(0.2) - ratio(0.6)), 0.01)
  # Without the pathway probabilities pmiss stays fixed.
  plain <- transform_with(data, brms::bf(mu ~ 1))
  expect_identical(.edt_fixed(plain)$pmiss, 0.5)
})

test_that("date summaries of a fit with pathway covariates take each pathway's covariates", { # nolint: line_length_linter.
  skip_on_cran()
  skip_if_no_cmdstan()
  data <- open_sim(60, 5)
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 0 + outcome, pmisshosp ~ 0 + pathway),
    family = brms::lognormal(), backend = "cmdstanr", chains = 1,
    iter = 40, warmup = 20, refresh = 0, seed = 1
  )))
  derived <- .edt_fit_pathway_covariates(fit)
  expect_setequal(derived, c("outcome", "pathway"))
  expect_identical(
    attr(derived, "values")$outcome, c(alive = "lived", dead = "died")
  )
  dates <- .edt_summarise_draws(
    epidisttree_date_draws(fit, data, ndraws = 10)
  )
  expect_length(unique(dates$.row), nrow(data))
  expect_true(all(is.finite(dates$p_happened)))
})
