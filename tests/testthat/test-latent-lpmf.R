# The latent likelihood of a set of rows is the sum over its rows, whatever
# the rows share. The probability of being in the line list is stored and
# read by later rows, so a row that reads the wrong one shows here.

test_that("rows on different root curves keep their own likelihood", {
  skip_if_no_cmdstan()
  d0 <- as.Date("2025-01-10")
  linelist <- data.frame(
    onset = d0 + c(0, 0, 2, 2), report = d0 + c(3, 3, 4, 4),
    site = c("a", "b", "b", "a"), stringsAsFactors = FALSE
  )
  data <- suppressMessages(as_epidist_tree_latent_model(
    linelist, epidisttree_delays("onset", "report"),
    obs_date = d0 + 5, date_min = d0 - 4, max_delay = 8, primary = "curve"
  ))
  # Curves that differ only after the first day of the window. The rows of
  # individuals are on that day, so their parameters are the same.
  formula <- brms::bf(mu ~ 1, lroot ~ root_day:site)
  sdata <- suppressMessages(epidist::epidist(
    data,
    formula = formula, family = brms::lognormal(), fn = brms::make_standata
  ))
  expect_length(unique(rows(unname(sdata$X_lroot[1:4, ]))), 1L)
  tdata <- transform_with(data, formula)
  expect_identical(tdata$edt_curve[1:4], c(1L, 2L, 2L, 1L))

  tdata <- tdata[1:4, ]
  tdata$n <- c(1, 3, 2, 1)
  fns <- compile_edt_functions(tdata)
  pars <- stan_dpars(tdata, list(
    mu = 1, sigma = 0.5, perror = 0.1, pmiss = 0.2, lroot = 0
  ))
  withr::local_seed(1)
  lq <- t(toy_lroot(attr(tdata, "edt_W"), n = 2))
  lpmf <- function(at) {
    return(latent_lpmf(fns, tdata, pars, lq = lq, at = at))
  }
  alone <- vapply(1:4, lpmf, numeric(1))
  expect_true(all(is.finite(alone)))
  expect_equal(lpmf(1:4), sum(alone), tolerance = 1e-12)
  expect_equal(lpmf(4:1), sum(alone), tolerance = 1e-12)
})
