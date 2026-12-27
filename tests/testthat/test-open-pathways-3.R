test_that("log_lik with pathway covariates in any term matches Stan", {
  skip_on_cran()
  skip_if_no_cmdstan()
  sim <- open_sim(40, 5)
  sim$site <- paste0(sim$grp, rep_len(1:3, nrow(sim)))
  expect_true(attr(sim, "edt_open"))
  formulas <- list(
    smooth = brms::bf(mu ~ s(age, by = outcome, k = 3), ppathdead ~ 1),
    group = brms::bf(mu ~ (1 | outcome), pmisshosp ~ outcome),
    interaction = brms::bf(mu ~ age * outcome, perrordeath ~ pathway),
    gp = brms::bf(mu ~ gp(age, by = outcome, k = 5, c = 5 / 4)),
    slope = brms::bf(mu ~ (age | outcome)),
    crossed = brms::bf(mu ~ (1 | grp:outcome), ppathdead ~ 1),
    delay_group = brms::bf(mu ~ outcome + (1 | grp), sigma ~ (1 | outcome)),
    monotonic = brms::bf(mu ~ mo(as.ordered(grp)) * outcome),
    offset = brms::bf(mu ~ outcome + offset(age / 50)),
    tensor = brms::bf(mu ~ outcome + t2(age, k = 4)),
    correlated = brms::bf(mu ~ outcome + (1 | p | grp), sigma ~ (1 | p | grp)),
    group_by = brms::bf(mu ~ outcome + (1 | gr(site, by = grp))),
    nonlinear = brms::bf(
      mu ~ a - b * age / 50, a ~ outcome, b ~ 1,
      nl = TRUE
    ),
    nonlinear_delay = brms::bf(mu ~ outcome) +
      brms::nlf(mudeath ~ a - b * age / 50) + brms::lf(a + b ~ 1)
  )
  for (term in names(formulas)) {
    fit <- made_up_fit(sim, formulas[[term]])
    code <- cmdstanr::write_stan_file(brms::stancode(fit))
    expect_true(stan_syntax_ok(code), label = term)
    expect_loglik_matches(sim, formulas[[term]], fit = fit, label = term)
  }
})

test_that("a fit with a pathway covariate in every kind of term matches Stan", {
  skip_on_cran()
  skip_if_no_cmdstan()
  sim <- open_sim(40, 5)
  formula <- brms::bf(
    mu ~ s(age, by = outcome, k = 3) + mo(as.ordered(grp)) * outcome +
      (age | outcome),
    sigma ~ gp(age, by = outcome, k = 5, c = 5 / 4), ppathdead ~ 1
  )
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    sim,
    formula = formula, family = brms::lognormal(), backend = "cmdstanr",
    chains = 1, iter = 40, warmup = 20, refresh = 0, seed = 1
  )))
  expect_loglik_matches(sim, formula, fit = fit)
  expect_loglik_matches(sim, formula, fit = fit, stan = TRUE)
  # The made-up draws of the test above have the names of a real fit's.
  made_up <- brms::variables(made_up_fit(sim, formula))
  expect_true(all(made_up %in% brms::variables(fit)))
})

test_that("open pathways combine with a root curve per group", {
  skip_on_cran()
  skip_if_no_cmdstan()
  data <- open_sim(40, 7, primary = "curve")
  data$grp <- factor(data$grp)
  formula <- brms::bf(
    mu ~ outcome, ppathdead ~ 1, lroot ~ s(root_day, by = grp, k = 4)
  )
  res <- expect_loglik_matches(data, formula)
  expect_length(unique(res$tdata$edt_curve), 2L)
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
  withr::local_seed(1)
  data <- open_sim(60, 5)
  fit <- made_up_fit(
    data, brms::bf(mu ~ 0 + outcome, pmisshosp ~ 0 + pathway)
  )
  derived <- .edt_fit_pathway_covariates(fit)
  expect_setequal(derived, c("outcome", "pathway"))
  expect_identical(
    attr(derived, "values")$outcome, c(alive = "lived", dead = "died")
  )
  dates <- quiet_tail(epidisttree_summarise_dates(
    epidisttree_date_draws(fit, data, ndraws = 10)
  ))
  expect_length(unique(dates$.row), nrow(data))
  expect_true(all(is.finite(dates$p_happened)))
})
