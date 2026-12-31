# Stops a knit when a fit has not converged, so that no figure or number is
# built on it. An article sources this file in its setup and calls
# `check_fit()` on each fit straight after fitting. An article that reads
# stored draws stores `fit_sampling()` of each fit with them, and calls
# `check_sampling()` on it when it reads them, so that neither a miss nor a
# new limit needs a refit. The job that fits calls `log_sampling()`.

# The limits for every parameter an article reports: the largest R-hat and
# the smallest bulk and tail effective sample size. A fit that misses them
# needs more iterations or a better model, not a looser limit.
reported_limits <- c(rhat = 1.01, ess_bulk = 400, ess_tail = 400)
# The limits for the coefficients of the root curve and the log posterior,
# which no article reports. An article that shows the curve should check it
# with `reported_limits`.
curve_limits <- c(rhat = 1.05, ess_bulk = 100, ess_tail = 100)
# The knit stops when a larger share of the draws than this is divergent. The
# number is our own choice, so any divergences below it are logged too.
divergent_limit <- 0.01

# Is each of `variable` a parameter of the root curve or the log posterior?
is_curve <- function(variable) {
  return(grepl("lroot|^edt_lq|^lp__$|^lprior", variable))
}

# A pattern for the names in the draws of the parameters one row of a table of
# priors is for. An empty group or coefficient stands for all of them, but not
# for those of another of the distributional parameters `dpars`.
prior_pattern <- function(class, coef, group, dpar, dpars) {
  part <- function(x) {
    return(if (nzchar(x)) paste0("\\Q", x, "\\E") else ".*")
  }
  prefix <- if (nzchar(dpar)) paste0(dpar, "_") else ""
  suffix <- if (nzchar(dpar)) paste0("_", dpar) else ""
  if (!nzchar(dpar) && length(dpars) > 0) {
    prefix <- paste0("(?!(", paste(dpars, collapse = "|"), ")_)")
  }
  # The intercept has a class of its own.
  if (class == "b" && !nzchar(coef)) prefix <- paste0(prefix, "(?!Intercept$)")
  pattern <- switch(class,
    Intercept = paste0("(b", suffix, "_Intercept|Intercept", suffix, ")"),
    sd = paste0("sd_", part(group), "__", prefix, part(coef)),
    b = ,
    sds = paste0(class, "_", prefix, part(coef), "(_[0-9]+)?"),
    class
  )
  return(paste0("^", pattern, "$"))
}

# Does the model of `fit` fix each of `variable` at a constant? It does so
# through a `constant()` prior or a number given in the formula.
is_fixed <- function(fit, variable) {
  prior <- as.data.frame(brms::prior_summary(fit))
  prior <- prior[startsWith(prior$prior, "constant("), ]
  fixed <- variable %in% names(fit$formula$pfix)
  for (i in seq_len(nrow(prior))) {
    pattern <- prior_pattern(
      prior$class[i], prior$coef[i], prior$group[i], prior$dpar[i],
      dpars = names(fit$formula$pforms)
    )
    fixed <- fixed | grepl(pattern, variable, perl = TRUE)
  }
  return(fixed)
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
  passes <- c(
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
  return(list(text = result, ok = isTRUE(all(passes))))
}

# What the diagnostics of `fit` are worked out from: the draws of each
# parameter that the model does not fix, and the number of divergent draws and
# of all draws. An article that fits each chain on its own stores this for
# each and gives them to `chain_sampling()` together.
sampling_draws <- function(fit) {
  draws <- posterior::as_draws_array(fit)
  # A parameter the model fixes has no diagnostics, and nor does the log prior
  # of a model whose priors are all flat. Any other whose draws are all the
  # same is stuck, and fails the check.
  constant <- apply(unclass(draws), 3, \(x) isTRUE(all(x == x[1])))
  variable <- posterior::variables(draws)
  draws <- posterior::subset_draws(
    draws,
    variable = variable[
      !(constant & (is_fixed(fit, variable) | variable == "lprior"))
    ]
  )
  divergent <- brms::nuts_params(fit, pars = "divergent__")$Value
  return(list(
    parameters = draws, divergent = sum(divergent), draws = length(divergent)
  ))
}

# The diagnostics of one fit from `chains`, a list with the
# `sampling_draws()` of each of its parts: a table with those of each
# parameter, and the number of divergent draws and of all draws.
# `mgcv` can build a different basis for the same smooth on another processor,
# so the coefficients of the root curve cannot be compared between parts that
# may come from different machines. The curve on each day can, so for more than
# one part it is checked in place of the coefficients.
chain_sampling <- function(chains) {
  draws <- do.call(
    posterior::bind_draws,
    c(lapply(chains, `[[`, "parameters"), along = "chain")
  )
  variable <- posterior::variables(draws)
  if (length(chains) > 1 && any(startsWith(variable, "edt_lq"))) {
    draws <- posterior::subset_draws(
      draws,
      variable = variable[!startsWith(variable, "bs_lroot_")]
    )
  }
  summ <- posterior::summarise_draws(draws, "rhat", "ess_bulk", "ess_tail")
  return(list(
    parameters = as.data.frame(summ),
    divergent = sum(vapply(chains, `[[`, numeric(1), "divergent")),
    draws = sum(vapply(chains, `[[`, numeric(1), "draws"))
  ))
}

# The diagnostics of `fit`, as `chain_sampling()` returns them.
fit_sampling <- function(fit) {
  return(chain_sampling(list(sampling_draws(fit))))
}

# Writes `sampling`, the diagnostics of a fit from `fit_sampling()`, to the
# log under the name `label`. Returns the text of those that are outside
# their limits.
log_sampling <- function(sampling, label, curve = curve_limits) {
  summ <- sampling$parameters
  on_curve <- is_curve(summ$variable)
  checks <- list(
    reported = worst_sampling(summ[!on_curve, ], reported_limits)
  )
  if (any(on_curve)) {
    checks$curve <- worst_sampling(summ[on_curve, ], curve)
  }
  share <- sampling$divergent / sampling$draws
  checks$divergences <- list(
    text = sprintf(
      "%.0f of %.0f draws (%.1f%%)",
      sampling$divergent, sampling$draws, 100 * share
    ),
    ok = share <= divergent_limit
  )
  result <- paste0(names(checks), ": ", vapply(checks, \(x) x$text, ""))
  # Divergences have a line only when there are any, so that it stands out.
  logged <- names(checks) != "divergences" | sampling$divergent > 0
  # Written to stderr, as knitr would capture a message into the article.
  cat(
    paste0("[sampling] ", label, " | ", result[logged], "\n"),
    sep = "", file = stderr()
  )
  ok <- vapply(checks, \(x) x$ok, logical(1))
  if (!all(ok)) {
    cat(
      paste0(
        "[sampling] ", label, " | outside the limits: ",
        toString(names(checks)[!ok]), "\n"
      ),
      file = stderr()
    )
  }
  return(invisible(result[!ok]))
}

# As `log_sampling()`, but stops if a diagnostic is outside its limit. With
# `known_miss`, for a fit that the article says does not work, it does not
# stop, and the log says if the fit now meets the limits.
check_sampling <- function(sampling, label, curve = curve_limits,
                           known_miss = FALSE) {
  missed <- log_sampling(sampling, label, curve)
  ok <- length(missed) == 0
  if (known_miss) {
    note <- if (ok) {
      "now meets the limits, so update the text that says it does not work"
    } else {
      "known to miss the limits"
    }
    # GitHub shows a line that starts so on the summary page of the run.
    mark <- if (ok && nzchar(Sys.getenv("GITHUB_ACTIONS"))) "::warning::"
    cat(paste0(mark, "[sampling] ", label, " | ", note, "\n"), file = stderr())
    return(invisible(sampling))
  }
  if (!ok) {
    stop(
      "The fit `", label, "` is outside the sampling limits. ",
      paste(missed, collapse = "; "), ".",
      call. = FALSE
    )
  }
  return(invisible(sampling))
}

# As `check_sampling()`, from the fit itself. Returns `fit`.
check_fit <- function(fit, label, curve = curve_limits, known_miss = FALSE) {
  check_sampling(fit_sampling(fit), label, curve, known_miss)
  return(invisible(fit))
}
