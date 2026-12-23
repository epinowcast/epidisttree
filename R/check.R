#' Check a fit for a chain that treats every date as wrong
#'
#' The likelihood has a second mode in which every recorded date is wrong.
#' A chain that lands there has an error probability, `perror`, near 1,
#' the root curve collapses and the delays come out short.
#' The default starting values make this rare, but a user's own `init`,
#' a wider prior or a different data set can still reach it.
#' R-hat does not catch it when every chain shares the mode.
#'
#' The check evaluates the error probability of each event, from the
#' shared `perror` and the event's offset, at one row per stratum of the
#' fit, with the model's formulas.
#' It averages the probability over the rows and then over the draws of
#' each chain.
#' It warns, with class `epidisttree_wrong_mode`, when any chain averages
#' above 0.9 for any event, whether or not the other chains agree.
#' The same warning comes from `summary()` of a fit, and from
#' [epidisttree_prob_draws()] and the other functions that return draws.
#' Muffle it with [suppressWarnings()] using that class.
#'
#' @param object A fit from [epidist::epidist()] with an
#'   `epidist_tree_model`.
#' @return A `tibble` with one row per chain and event, with columns
#'   `.chain`, `event` (`"perror"` when every event shares one value, and
#'   otherwise the event's key as in its `perror<event>` offset), `perror`
#'   (the chain's mean probability) and `flagged`. It is returned invisibly.
#'   `.chain` is `NA` when the draws are a subset.
#' @family postprocess
#' @examples
#' \dontrun{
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
#' }
#' @export
epidisttree_check_fit <- function(object) {
  pp <- .edt_prepare_draws(object, .edt_default_newdata(object))
  means <- .edt_wrong_mode(pp$prep, pp$index)
  .edt_warn_wrong_mode(means)
  return(invisible(means))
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
