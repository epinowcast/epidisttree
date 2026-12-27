#' Check a fit
#'
#' Looks for three problems that R-hat and the other diagnostics of `brms` do
#' not show. It warns about each one it finds and returns what it looked at.
#'
#' * `wrong_dates`: a chain can settle where every recorded date is treated as
#'   wrong. Its error probability, `perror`, is then near 1 and the delays are
#'   too short. The default starting values make this rare, but it can still
#'   happen with your own `init`, a wider prior or other data. R-hat does not
#'   show it when every chain does this.
#' * `error_reach`: an error kernel (see [epidisttree_family()]) extends to a
#'   distance set by the prior on its scale. When the posterior of the scale is
#'   higher, the kernel is cut short.
#' * `delay_tail`: a delay is cut at its `max_delay`, and a recorded delay
#'   longer than that is read as a wrong date. When more than 0.1% of a fitted
#'   delay is beyond its `max_delay`, the cut matters.
#'
#' The checks use one row per stratum of the fit, with the model's formulas.
#' For `wrong_dates` the error probability of each event, from the shared
#' `perror` and the event's offset, is averaged over the rows and then over the
#' draws of each chain. A chain is flagged when it averages above 0.9 for any
#' event, whether or not the other chains agree.
#'
#' The warnings have the classes `epidisttree_wrong_mode`,
#' `epidisttree_error_reach` and `epidisttree_delay_tail`. The same warnings
#' come from `summary()` of a fit, and from [epidisttree_prob_draws()] and the
#' other functions that return draws. Muffle one with [suppressWarnings()]
#' using its class.
#'
#' @param object A fit from [epidist::epidist()] with an
#'   `epidist_tree_model`.
#' @return A list of three `tibble`s, returned invisibly. The column `flagged`
#'   of each says which rows gave a warning.
#'
#'   * `wrong_dates` has one row per chain and event, with `.chain`, `event`
#'     (`"perror"` when every event shares one value, and otherwise the
#'     event's key as in its `perror<event>` offset) and `perror`, the chain's
#'     mean probability.
#'   * `error_reach` has one row per error kernel, with `parameter`, the name
#'     of its scale, `reach`, the days the kernel extends to in the fit, and
#'     `needed`, the days it needs. It has no rows with uniform errors alone.
#'   * `delay_tail` has one row per delay, with `delay`, its name in
#'     [epidisttree_delays()], `max_delay`, `beyond`, the largest share of the
#'     delay beyond it over the strata, and `.row`, the stratum with that
#'     share.
#' @family postprocess
#' @examplesIf interactive()
#' delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
#' sim <- simulate_epidisttree(
#'   100, delays,
#'   mean = c(3, 5), sd = c(2, 3),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
#' )
#' data <- as_epidist_tree_model(
#'   sim$observed, delays,
#'   obs_date = Inf, date_min = as.Date("2025-01-01")
#' )
#' fit <- epidist::epidist(
#'   data,
#'   formula = mu ~ 1, family = brms::lognormal(),
#'   chains = 2, cores = 2, refresh = 0
#' )
#' epidisttree_check_fit(fit)
#' @export
epidisttree_check_fit <- function(object) {
  pp <- .edt_prepare_draws(object, .edt_default_newdata(object))
  means <- .edt_wrong_mode(pp$prep, pp$index)
  .edt_warn_wrong_mode(means)
  return(invisible(c(list(wrong_dates = means), pp$checks)))
}

# Mean error probability above which a chain treats every date as wrong.
.edt_wrong_bar <- 0.9

#' Mean error probability of each chain and event
#'
#' Uses the probabilities of the prepared draws, so covariates, random
#' effects and fixed values in the `perror` formulas are handled as in the
#' likelihood. Rows are averaged first, using at most `max_rows` of them
#' spread over `newdata`, and draws second.
#' @param prep A `brmsprep` object.
#' @param index Draw index from [.edt_prepare_draws()].
#' @param max_rows Most rows of `prep` to evaluate.
#' @return A `tibble` with `.chain`, `event`, `perror` and `flagged`.
#' @keywords internal
.edt_wrong_mode <- function(prep, index, max_rows = 100L) {
  offsets <- .edt_family_info(prep)$spec$offsets$perror
  n <- prep$nobs
  rows <- unique(round(seq(1, n, length.out = min(n, max_rows))))
  total <- 0
  for (i in rows) {
    p <- .edt_event_prob(prep, "perror", offsets, i)
    total <- total + matrix(p, nrow = prep$ndraws)
  }
  total <- total / length(rows)
  events <- if (ncol(total) == 1L) "perror" else sub("^perror", "", offsets)
  # `NA` chains, from a subset of draws, form one group.
  chain <- factor(index$.chain, exclude = NULL)
  out <- lapply(seq_along(events), function(k) {
    means <- tapply(total[, k], chain, mean)
    return(tibble::tibble(
      .chain = as.integer(as.character(names(means))),
      event = events[k], perror = as.numeric(means)
    ))
  })
  out <- do.call(rbind, out)
  out$flagged <- out$perror > .edt_wrong_bar
  return(out)
}

#' Warn about chains that treat every date as wrong
#' @param means Output of [.edt_wrong_mode()].
#' @return `NULL`, invisibly.
#' @keywords internal
.edt_warn_wrong_mode <- function(means) {
  bad <- means[means$flagged, ]
  if (nrow(bad) == 0) {
    return(invisible(NULL))
  }
  bar <- .edt_wrong_bar
  events <- unique(bad$event)
  chains <- unique(bad$.chain)
  where <- if (anyNA(chains)) {
    "in the draws"
  } else {
    "in {cli::qty(length(chains))}chain{?s} {chains}"
  }
  cli_warn(
    c(
      paste(
        "Error probability above {bar} for {.val {events}}", where
      ),
      i = "Every recorded date is treated as wrong in this mode.
      Refit with a different {.arg seed} or {.arg init}."
    ),
    class = "epidisttree_wrong_mode"
  )
  return(invisible(NULL))
}

#' Warn when a fit's error kernel may be cut by its reach
#'
#' The reach is set before fitting from the prior on each kernel's scale
#' (see [.edt_error_reach()]). If the posterior puts the scale higher, the
#' kernel the fit used was cut short of where it would fall below 1% of
#' its peak.
#' @param prep A `brmsprep` of a `epidisttree` fit.
#' @return A `tibble`, invisibly, with one row per kernel and columns
#'   `parameter`, `reach`, `needed` and `flagged`, as in
#'   [epidisttree_check_fit()]. It warns when the 99th percentile of a
#'   kernel's posterior scale needs a longer reach than the fit used.
#' @keywords internal
.edt_check_reach <- function(prep) {
  info <- .edt_family_info(prep)
  reach <- prep$data$edt_error_reach %||% info$error_reach
  kinds <- info$error %||% "uniform"
  size <- .edt_kernel_sizes(kinds)
  size <- size[size %in% info$spec$dpars]
  out <- tibble::tibble(
    parameter = unname(size), reach = rep(as.integer(reach), length(size)),
    needed = NA_integer_, flagged = NA
  )
  for (k in seq_along(size)) {
    kind <- names(size)[k]
    s <- stats::quantile(
      as.numeric(brms::get_dpar(prep, size[[kind]])), 0.99,
      names = FALSE
    )
    needed <- as.integer(ceiling(s * .edt_error_kernels()[[kind]]$reach))
    out$needed[k] <- needed
    out$flagged[k] <- needed > reach
    if (out$flagged[k]) {
      cli_warn(c(
        "The posterior of {.code {size[[kind]]}} needs an error kernel
        reaching {needed} days, but the fit used {reach}.",
        i = "Wrong dates further from their true date than {reach} days
        were read as uniform. Refit with a wider prior on
        {.code {size[[kind]]}}."
      ), class = "epidisttree_error_reach")
    }
  }
  return(invisible(out))
}

#' Warn when a fitted delay has mass beyond its maximum delay
#'
#' A delay is cut at its `max_delay`, and a recorded delay longer than that
#' is read as a wrong date. If the fitted delay puts more than 0.1% of its
#' mass beyond the maximum, the cut matters. The mass is that of the delay
#' at the posterior median of its parameters, and the largest over the rows
#' of the data.
#' @param prep A `brmsprep` of a `epidisttree` fit.
#' @param tail The share of a delay's mass beyond its maximum above which
#'   to warn.
#' @return A `tibble`, invisibly, with one row per delay and columns `delay`,
#'   `max_delay`, `beyond`, `.row` and `flagged`, as in
#'   [epidisttree_check_fit()]. It warns for each delay with more mass beyond
#'   its maximum than `tail`.
#' @keywords internal
.edt_check_delay_tail <- function(prep, tail = 0.001) {
  info <- .edt_family_info(prep)
  out <- lapply(seq_len(nrow(info$delays)), function(k) {
    fam <- info$delays$family[[k]]
    delay_dist <- epidist::epidist_family_dist(fam)
    pars <- lapply(info$spec$delay[[k]], function(dpar) {
      draws <- as.matrix(brms::get_dpar(prep, dpar))
      return(apply(draws, 2, stats::median))
    })
    mx <- unname(info$max_delay[[k]])
    mass <- 1 - do.call(delay_dist$p, c(
      list(mx), delay_dist$args(stats::setNames(pars, delay_dist$dpars))
    ))
    # Empty when no row has a delay that can be evaluated.
    at_row <- which.max(mass)
    beyond <- if (length(at_row) > 0) mass[[at_row]] else NA_real_
    flagged <- !is.na(beyond) && beyond > tail
    if (flagged) {
      cli_warn(c(
        "The fitted {.val {info$delays$name[[k]]}} delay has
        {round(100 * beyond, 1)}% of its mass beyond its
        {.arg max_delay} of {mx} days, at most in row {at_row} of the data.",
        i = "Recorded delays that long were read as wrong dates. Refit
        with a higher {.arg max_delay} or {.arg obs_time_threshold}."
      ), class = "epidisttree_delay_tail")
    }
    return(tibble::tibble(
      delay = info$delays$name[[k]], max_delay = mx, beyond = beyond,
      .row = if (length(at_row) > 0) unname(at_row) else NA_integer_,
      flagged = flagged
    ))
  })
  return(invisible(do.call(rbind, out)))
}
