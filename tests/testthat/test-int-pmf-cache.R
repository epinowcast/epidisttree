skip_on_cran()
skip_if_not_installed("cmdstanr")
skip_if(
  is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
  "CmdStan not installed"
)

test_that("brms methods match the uncached methods on a real fit", {
  withr::local_seed(2)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  sim <- simulate_epidisttree(
    40, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
    obs_date = as.Date("2025-02-20")
  )
  observed <- sim$observed
  # A continuous covariate gives every row its own delay parameters.
  observed$x <- seq(-1, 1, length.out = nrow(observed))
  data <- suppressMessages(as_epidist_tree_model(
    observed, delays,
    obs_date = as.Date("2025-02-20"), max_delay = 20, primary = "uniform"
  ))
  fit <- suppressMessages(epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1 + x), family = brms::lognormal(),
    backend = "cmdstanr", chains = 1, iter = 200, refresh = 0, seed = 1
  ))
  bare <- fit
  # brms may take the family from the formula, so strip both.
  bare$family$edt_cache <- NULL
  bare$formula$family$edt_cache <- NULL
  expect_null(bare$family$edt_cache)
  expect_null(bare$formula$family$edt_cache)
  nd <- fit$data[1:10, ]
  # The baseline must build each row's pmfs alone.
  built <- new.env()
  built$n <- 0L
  local({
    local_mocked_bindings(.edt_delay_strata = function(prep, k) {
      built$n <- built$n + 1L
      return(NULL)
    })
    expect_true(all(is.finite(brms::log_lik(bare))))
  })
  expect_identical(built$n, 0L)
  for (args in list(
    list(), list(draw_ids = c(9, 2, 30)), list(newdata = nd),
    list(newdata = nd, draw_ids = 1:15)
  )) {
    ll <- do.call(brms::log_lik, c(list(fit), args))
    expect_equal(
      ll, do.call(brms::log_lik, c(list(bare), args)),
      tolerance = 1e-8
    )
    set.seed(5)
    pp <- do.call(brms::posterior_predict, c(list(fit), args))
    set.seed(5)
    expect_identical(
      pp, do.call(brms::posterior_predict, c(list(bare), args))
    )
  }
  expect_length(ls(fit$family$edt_cache, all.names = TRUE), 0L)
})
