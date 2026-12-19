skip_if_no_cmdstan()

test_that("the latent likelihood does not depend on the order of the delays", { # nolint: line_length_linter.
  # Delays out of the order of their events, so a parent has a later index
  # than its child.
  swapped <- with_families(
    epidisttree_delays(
      from = c("hosp", "onset", "onset"),
      to = c("death", "hosp", "report"),
      name = c("hd", "oh", "a")
    ),
    epidisttree_family("weibull", oh = "gamma", a = "lognormal")
  )
  expect_gt(
    max(.edt_delay_structure(swapped)$parent[1, ] -
      seq_along(.edt_delay_structure(swapped)$parent[1, ])),
    0
  )
  for (case in c("all_observed", "hosp_missing")) {
    dates <- toy_cases()[[case]]$dates
    # The first delay takes the base names of its family's parameters.
    got <- latent_vs_marginal(
      swapped, dates,
      list(
        mu = 2.5, shape = 1.5, muoh = 2, shapeoh = 2, mua = 0.8,
        sigmaa = 0.5, perror = 0.1, pmiss = 0.2
      )
    )
    expect_equal(got$latent, got$marginal, tolerance = 2e-3, label = case)
  }
})

test_that("the latent likelihood with no observation time is the marginal", { # nolint: line_length_linter.
  toy <- toy_structure()
  for (case in c("all_observed", "hosp_missing", "onset_missing")) {
    dates <- toy_cases()[[case]]$dates
    got <- latent_vs_marginal(
      toy$delays, dates, latent_vs_marginal_pars(),
      inf = TRUE
    )
    expect_equal(got$latent, got$marginal, tolerance = 2e-3, label = case)
  }
})
