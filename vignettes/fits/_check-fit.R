# Stops a knit when a fit has not converged, so that no figure or number is
# built on it. An article sources this file in its setup and calls
# `check_fit()` on each fit straight after fitting.

# A fit fails if its largest R-hat or number of divergent transitions is over
# the limit, or its smallest bulk or tail effective sample size is under it.
# A limit of NA is not checked.
fit_limits <- list(
  rhat = NA, ess_bulk = NA, ess_tail = NA, divergences = NA
)

# The largest R-hat, the smallest effective sample sizes and the number of
# divergent transitions of a `brms` fit, with the parameter each belongs to.
fit_sampling <- function(fit) {
  draws <- posterior::as_draws_array(fit)
  draws <- posterior::subset_draws(
    draws,
    variable = setdiff(posterior::variables(draws), "lprior")
  )
  summ <- posterior::summarise_draws(draws, "rhat", "ess_bulk", "ess_tail")
  # A fixed parameter does not vary, so it has no diagnostics.
  fixed <- apply(unclass(draws), 3, \(x) all(x == x[1]))
  summ <- summ[!fixed[summ$variable], ]
  divergent <- brms::nuts_params(fit, pars = "divergent__")
  value <- c(
    rhat = max(summ$rhat), ess_bulk = min(summ$ess_bulk),
    ess_tail = min(summ$ess_tail), divergences = sum(divergent$Value)
  )
  # A parameter whose diagnostic is missing is the worst one.
  first <- function(x) summ$variable[order(x, na.last = FALSE)[1]]
  worst <- c(
    rhat = first(-summ$rhat), ess_bulk = first(summ$ess_bulk),
    ess_tail = first(summ$ess_tail)
  )
  return(list(value = value, worst = worst))
}

# Writes the diagnostics of `fit` to the log of the knit and stops if they
# are outside `limits`. `label` names the fit in both. Returns `fit`.
check_fit <- function(fit, label, limits = fit_limits) {
  sampling <- fit_sampling(fit)
  value <- sampling$value
  worst <- sampling$worst
  result <- sprintf(
    paste(
      "%s: rhat %.3f (%s), ess_bulk %.0f (%s), ess_tail %.0f (%s),",
      "divergences %.0f"
    ),
    label, value[["rhat"]], worst[["rhat"]],
    value[["ess_bulk"]], worst[["ess_bulk"]],
    value[["ess_tail"]], worst[["ess_tail"]], value[["divergences"]]
  )
  # Written to stderr, as knitr would capture a message into the article.
  cat("[sampling] ", result, "\n", sep = "", file = stderr())
  limit <- unlist(limits)[names(value)]
  over <- names(value) %in% c("rhat", "divergences")
  # A diagnostic that cannot be computed, as when a chain is stuck, fails.
  passes <- ifelse(over, value <= limit, value >= limit)
  failed <- !is.na(limit) & (is.na(value) | !passes)
  if (any(failed)) {
    stop(
      "The fit did not converge. ", result, ". Outside the limit for ",
      toString(names(value)[failed]), ".",
      call. = FALSE
    )
  }
  return(invisible(fit))
}
