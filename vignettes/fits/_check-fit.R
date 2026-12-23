# Stops a knit when a fit has not converged, so that no figure or number is
# built on it. An article sources this file in its setup and calls
# `check_fit()` on each fit straight after fitting.

# The limits for every parameter an article reports: the largest R-hat and
# the smallest bulk and tail effective sample size. A fit that misses them
# needs more iterations or a better model, not a looser limit.
reported_limits <- c(rhat = 1.01, ess_bulk = 400, ess_tail = 400)
# The limits for the coefficients of the root curve and the log posterior,
# which no article reports. An article that shows the curve should check it
# with `reported_limits`.
curve_limits <- c(rhat = 1.05, ess_bulk = 100, ess_tail = 100)
# The largest share of the draws that may be divergent.
divergent_limit <- 0.01

# Is each of `variable` a parameter of the root curve or the log posterior?
is_curve <- function(variable) {
  return(grepl("lroot|^edt_lq|^lp__$|^lprior", variable))
}

# The largest R-hat and the smallest effective sample sizes of the
# parameters `summ` summarises, whether each is within `limits`, and the text
# for the log.
worst_sampling <- function(summ, limits) {
  # Turned round so that the worst is always the smallest. A diagnostic that
  # cannot be computed, as when a chain is stuck, is the worst of all.
  worst <- c(
    rhat = order(-summ$rhat, na.last = FALSE)[1],
    ess_bulk = order(summ$ess_bulk, na.last = FALSE)[1],
    ess_tail = order(summ$ess_tail, na.last = FALSE)[1]
  )
  value <- c(
    rhat = summ$rhat[worst[["rhat"]]],
    ess_bulk = summ$ess_bulk[worst[["ess_bulk"]]],
    ess_tail = summ$ess_tail[worst[["ess_tail"]]]
  )
  within <- c(
    value[["rhat"]] <= limits[["rhat"]],
    value[["ess_bulk"]] >= limits[["ess_bulk"]],
    value[["ess_tail"]] >= limits[["ess_tail"]]
  )
  result <- sprintf(
    "rhat %.4f (%s), ess_bulk %.0f (%s), ess_tail %.0f (%s)",
    value[["rhat"]], summ$variable[worst[["rhat"]]],
    value[["ess_bulk"]], summ$variable[worst[["ess_bulk"]]],
    value[["ess_tail"]], summ$variable[worst[["ess_tail"]]]
  )
  return(list(text = result, ok = isTRUE(all(within))))
}

# Writes the diagnostics of `fit` to the log of the knit and stops if one is
# outside its limit. `label` names the fit in both. Returns `fit`.
check_fit <- function(fit, label, curve = curve_limits) {
  draws <- posterior::as_draws_array(fit)
  # A fixed parameter does not vary, so it has no diagnostics.
  varies <- apply(unclass(draws), 3, \(x) !isTRUE(all(x == x[1])))
  draws <- posterior::subset_draws(draws, variable = names(which(varies)))
  summ <- posterior::summarise_draws(draws, "rhat", "ess_bulk", "ess_tail")
  on_curve <- is_curve(summ$variable)
  checks <- list(
    reported = worst_sampling(summ[!on_curve, ], reported_limits)
  )
  if (any(on_curve)) {
    checks$curve <- worst_sampling(summ[on_curve, ], curve)
  }
  divergent <- brms::nuts_params(fit, pars = "divergent__")$Value
  checks$divergences <- list(
    text = sprintf(
      "%.0f of %.0f draws (%.1f%%)",
      sum(divergent), length(divergent), 100 * mean(divergent)
    ),
    ok = mean(divergent) <= divergent_limit
  )
  result <- paste0(names(checks), ": ", vapply(checks, \(x) x$text, ""))
  # Written to stderr, as knitr would capture a message into the article.
  cat(
    paste0("[sampling] ", label, " | ", result, "\n"),
    sep = "", file = stderr()
  )
  ok <- vapply(checks, \(x) x$ok, logical(1))
  if (!all(ok)) {
    stop(
      "The fit `", label, "` is outside the sampling limits. ",
      paste(result[!ok], collapse = "; "), ".",
      call. = FALSE
    )
  }
  return(invisible(fit))
}
