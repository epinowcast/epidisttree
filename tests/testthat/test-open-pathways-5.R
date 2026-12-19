test_that("log_lik with pathway covariates in more terms matches Stan", {
  skip_on_cran()
  skip_if_no_cmdstan()
  expect_loglik_matches(list(
    slope = brms::bf(mu ~ (age | outcome)),
    crossed = brms::bf(mu ~ (1 | grp:outcome), ppathdead ~ 1),
    delay_group = brms::bf(mu ~ outcome + (1 | grp), sigma ~ (1 | outcome)),
    monotonic = brms::bf(mu ~ mo(as.ordered(grp)) * outcome)
  ))
})
