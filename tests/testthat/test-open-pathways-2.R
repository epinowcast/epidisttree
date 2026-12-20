test_that("log_lik with pathway covariates in any term matches Stan", {
  skip_on_cran()
  skip_if_no_cmdstan()
  expect_loglik_matches(list(
    smooth = brms::bf(mu ~ s(age, by = outcome, k = 3), ppathdead ~ 1),
    group = brms::bf(mu ~ (1 | outcome), pmisshosp ~ outcome),
    interaction = brms::bf(mu ~ age * outcome, perrordeath ~ pathway),
    gp = brms::bf(mu ~ gp(age, by = outcome, k = 5, c = 5 / 4))
  ))
})
