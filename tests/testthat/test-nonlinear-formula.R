test_that("the main formula can be non-linear", {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  day <- as.Date("2025-01-01")
  data <- suppressMessages(as_epidist_tree_model(
    data.frame(onset = day, report = day + 3, hosp = day + 5, x = 1:5),
    delays,
    obs_date = Inf, max_delay = 10, primary = "uniform"
  ))
  family <- epidist::epidist_family(data, brms::lognormal())
  main <- function(formula) {
    out <- epidist::epidist_formula(data, family, formula)$formula
    return(out[[3]])
  }
  # The formula is an expression, not terms to expand or cancel.
  for (f in c("a * exp(-b * x)", "a - b * x", "a / (1 + x)^b")) { # nolint
    formula <- brms::bf(
      stats::as.formula(paste("mu ~", f)), a + b ~ 1,
      nl = TRUE
    )
    expect_identical(main(formula), str2lang(f))
  }
  expect_identical(main(brms::bf(mu ~ x)), quote(x))
  expect_identical(main(brms::bf(~x)), quote(x))
})
