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

test_that("rows that share a delay's probabilities share its parameters", {
  # Stan works out a delay once for all of the rows that share it, so a formula
  # that leaves out one of its covariates would give rows the wrong delay.
  data <- open_sim(40, 5)
  formulas <- list(
    main = brms::bf(mu ~ a - b * age / 50, a + b ~ 1, nl = TRUE),
    part = brms::bf(mu ~ a - exp(b) * age / 50, a ~ grp, b ~ 1, nl = TRUE),
    nested = brms::bf(mu ~ a * age / 50, nl = TRUE) +
      brms::nlf(a ~ c0 + c1) + brms::lf(c0 ~ 1, c1 ~ outcome),
    delay = brms::bf(mu ~ 1) + brms::nlf(mudeath ~ a - b * age / 50) +
      brms::lf(a ~ grp, b ~ 1),
    sd = brms::bf(mu ~ 1) + brms::nlf(sigma ~ a - b * age / 50) +
      brms::lf(a + b ~ 1)
  )
  for (name in names(formulas)) {
    fit <- made_up_fit(data, formulas[[name]])
    prep <- brms::prepare_predictions(fit, draw_ids = 1:3)
    tdata <- suppressWarnings(transform_with(data, formulas[[name]]))
    rows <- which(tdata$n > 0)
    delays <- .edt_dpar_spec(tdata)$delay
    moved <- 0
    for (k in seq_along(delays)) {
      shared <- attr(tdata, "edt_spmf")[tdata$edt_stratum[rows], k]
      for (dpar in delays[[k]]) {
        x <- vapply(rows, function(i) {
          return(rep_len(.edt_get_dpar(prep, dpar, i), 3))
        }, numeric(3))
        moved <- max(moved, apply(x, 1, stats::sd))
        expect_identical(
          x, x[, match(shared, shared)],
          label = paste(name, dpar)
        )
      }
    }
    expect_gt(moved, 0.01)
  }
})
