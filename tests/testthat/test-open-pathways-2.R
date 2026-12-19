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
