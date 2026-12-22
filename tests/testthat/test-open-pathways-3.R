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
  dates <- quiet_tail(epidisttree_summarise_dates(
    epidisttree_date_draws(fit, data, ndraws = 10)
  ))
  expect_length(unique(dates$.row), nrow(data))
  expect_true(all(is.finite(dates$p_happened)))
})
