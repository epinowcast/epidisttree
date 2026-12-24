# `update()` reads the number of draws and chains of a fit, which an empty
# one lacks.
refit <- function(fit, newdata, ...) {
  skip_if_not_installed("rstan")
  draws <- list(structure(list(), args = list(control = list())))
  fit$fit <- methods::new(
    methods::getClass("stanfit", where = asNamespace("rstan")),
    sim = list(
      iter = 20, warmup = 10, chains = 1, thin = 1, samples = draws
    )
  )
  return(suppressWarnings(suppressMessages(stats::update(
    fit,
    newdata = newdata, empty = TRUE, recompile = TRUE, ...
  ))))
}
