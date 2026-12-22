skip_on_cran()
skip_if_no_cmdstan()
skip_if_not_installed("callr")

test_that("a threaded fit with rows per pathway matches the unthreaded one", {
  withr::local_seed(3)
  data <- block_data(23)
  # The block size is the grainsize `epidist_fit_args()` gives.
  expect_same_density(
    data, brms::bf(mu ~ outcome),
    thr = brms::threading(2), tpc = c(1L, 2L, 4L)
  )
})

test_that("a grainsize that cuts a block stops the fit", {
  withr::local_seed(3)
  data <- block_data(23)
  form <- brms::bf(mu ~ outcome)
  build <- function(fn) {
    return(suppressMessages(epidist::epidist(
      data,
      formula = form, family = brms::lognormal(), fn = fn,
      threads = brms::threading(2)
    )))
  }
  sdata <- unclass(build(brms::make_standata))
  # The grainsize is data, so a smaller one cuts the blocks.
  expect_gt(sdata$grainsize, 3L)
  sdata$grainsize <- 3L
  out <- threaded_output(build(brms::make_stancode), sdata)
  expect_match(out, "whole blocks")
})
