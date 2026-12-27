#' Posterior draws of the true dates of each individual
#'
#' For each posterior draw, samples each individual's true event dates and
#' whether each recorded date is wrong, given the delays, error and
#' missingness probabilities of that draw. The draws are in the long format
#' of `tidybayes`, so summarise them afterwards, for example with
#' [epidisttree_summarise_dates()].
#'
#' @inheritSection epidisttree_delay_parameter_draws New data
#' @inheritParams epidisttree_prob_draws
#' @param ndraws Number of posterior draws. `NULL`, the default, uses all of
#'   them, as in `epidist`. The time taken and the size of the output grow
#'   with the number of draws times the number of individuals, so give a
#'   smaller number for a large line list. With a subset, `.chain` and
#'   `.iteration` are `NA`, as in `tidybayes`.
#' @param newdata The individuals, an `epidist_tree_model` from
#'   [as_epidist_tree_model()] with one row per individual. `NULL`,
#'   the default, uses the data the model was fitted to. These are
#'   aggregated to unique patterns of recorded dates, so each row is
#'   expanded to one individual per count, numbered in order. `fit$data` is
#'   not accepted, as it does not hold the calendar dates.
#' @return A `tibble` with one row per individual, event in their pathway
#'   and draw. Columns are the strata columns (the variables in the model's
#'   formulas, less any derived from the pathway, which follow the sampled
#'   `pathway`), `.row` (the individual's row), `.chain`,
#'   `.iteration`, `.draw`, `id` (the `id` column given to
#'   [as_epidist_tree_model()], or the row), `pathway`, `event`,
#'   the `recorded` date, the sampled true `date`
#'   and `error`, whether the recorded date is wrong in that draw (`NA` if
#'   it is unrecorded). A variable with the name of another column is left
#'   out, with a message. A true date after the observation time means the
#'   event has not happened yet.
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
#' head(epidisttree_date_draws(fit, data, ndraws = 20))
#' @export
epidisttree_date_draws <- function(object, newdata = NULL, ndraws = NULL,
                                   ...) {
  rows <- .edt_pathway_data(object, .edt_individual_rows(object, newdata))
  pp <- .edt_prepare(object, rows, ndraws, ...)
  return(tibble::as_tibble(.edt_date_rows(pp$prep, rows, function(s) {
    return(.edt_row_draws(s, pp$index))
  }, strata = .edt_individual_strata(object, rows))))
}

#' Sample the true dates of every row and apply a function to each
#' @param prep A `brmsprep` object for the rows of `data`.
#' @param data An `epidist_tree_model`.
#' @param fun A function of one row's samples, a list with `row`, `id`,
#'   `pathway` (the pathway of each draw), `events`, `recorded` (dates),
#'   `tobs` (the row's observation time as days since 1970-01-01), `tcens`
#'   (the last day the row's events could be recorded, on the same scale,
#'   which is `tobs` without a last contact date), `true` (a
#'   draws by events matrix of true dates as days since 1970-01-01, `NA` for
#'   an event the draw's pathway does not have) and `error` (a draws by
#'   events logical matrix, `NA` for unrecorded events), `pars` (the
#'   parameters of each possible pathway), `pick` (each draw's position in
#'   the possible pathways), `ev` (the indices of the events) and `n_events`
#'   (the number of events in the structure). It returns a data frame.
#'   A row with more than one possible pathway samples a pathway for
#'   each draw from its posterior, and its events are those of every
#'   possible pathway.
#' @param strata `NULL` or the strata columns of `data`, put first.
#' @return The row-bound output of `fun`.
#' @keywords internal
.edt_date_rows <- function(prep, data, fun, strata = NULL) {
  # Rows of an individual under another pathway are read with its own row.
  own <- which(data$n > 0)
  out <- vector("list", length(own))
  for (j in seq_along(own)) {
    i <- own[j]
    rw <- .edt_prep_row(i, prep)
    st <- rw$st
    paths <- .edt_node_pathways(rw, prep, sides = 0L)
    set <- paths$set
    ups <- .edt_pathway_ups(paths)
    smps <- Map(.edt_sample, paths$rows[set], ups)
    pick <- .edt_pick_pathway(set, ups, paths$lpp)
    true <- .edt_picked(lapply(smps, `[[`, "true"), pick)
    error <- .edt_picked(lapply(smps, `[[`, "error"), pick)
    anchor <- as.integer(data$.anchor[i])
    ev <- which(colSums(st$active[set, , drop = FALSE]) > 0)
    id_row <- data$edt_unit[i]
    out[[j]] <- fun(list(
      row = id_row,
      id = if (".id" %in% names(data)) data$.id[i] else id_row,
      pathway = st$pathways[set[pick]],
      events = st$events[ev],
      recorded = as.Date(anchor + rw$dates[ev]),
      tobs = as.numeric(data$.obs_date[i]),
      tcens = if (.edt_is_inf(rw$tcens)) {
        Inf
      } else {
        anchor + rw$tcens
      },
      true = anchor + true[, ev, drop = FALSE],
      error = error[, ev, drop = FALSE],
      pars = lapply(paths$rows[set], `[[`, "pars"), pick = pick, ev = ev,
      n_events = length(st$events)
    ))
  }
  at <- rep(own, vapply(out, nrow, integer(1)))
  return(.edt_add_strata(do.call(rbind, out), strata, at))
}

#' Posterior probability of each pathway of a row
#'
#' Proportional to the pathway's probability times the row's unnormalised
#' likelihood under it.
#' @param set The row's possible pathways.
#' @param ups The output of [.edt_messages()] for each pathway in `set`.
#' @param lpp A draw by pathway matrix of log pathway probabilities, or
#'   `NULL` with one pathway.
#' @return A matrix with a row for each draw and a column for each pathway in
#'   `set`.
#' @keywords internal
.edt_pathway_weights <- function(set, ups, lpp) {
  n_s <- length(ups[[1]]$ltotal)
  if (length(set) == 1L) {
    return(matrix(1, n_s, 1))
  }
  lw <- vapply(seq_along(set), function(j) {
    return(lpp[, set[j]] + ups[[j]]$ltotal)
  }, numeric(n_s))
  return(exp(.edt_row_log_softmax(matrix(lw, nrow = n_s))))
}

#' Pathway of each draw of a row
#'
#' Samples each draw's pathway from its posterior given the row's dates.
#' @inheritParams .edt_pathway_weights
#' @return The position in `set` of each draw's pathway.
#' @keywords internal
.edt_pick_pathway <- function(set, ups, lpp) {
  w <- .edt_pathway_weights(set, ups, lpp)
  if (length(set) == 1L) {
    return(rep(1L, nrow(w)))
  }
  return(apply(w, 1, function(p) {
    return(sample.int(length(p), 1, prob = p))
  }))
}

#' Take each row of a matrix from the pathway it picked
#' @param x A list with a matrix for each possible pathway, all of one size.
#' @param pick The index in `x` for each row, from [.edt_pick_pathway()].
#' @return A matrix of that size.
#' @keywords internal
.edt_picked <- function(x, pick) {
  out <- x[[1]]
  for (h in seq_along(x)[-1]) {
    at <- pick == h
    out[at, ] <- x[[h]][at, ]
  }
  return(out)
}

#' Long draws of one row's true dates
#' @param s One row's samples, as passed to `fun` by [.edt_date_rows()].
#' @param index The `index` of [.edt_prepare()] for the draws.
#' @return A data frame as returned by [epidisttree_date_draws()].
#' @keywords internal
.edt_row_draws <- function(s, index) {
  n_s <- nrow(s$true)
  n_ev <- length(s$events)
  out <- data.frame(
    .row = s$row,
    index[rep(seq_len(n_s), n_ev), , drop = FALSE],
    id = s$id, pathway = rep(s$pathway, n_ev),
    event = rep(s$events, each = n_s),
    recorded = rep(s$recorded, each = n_s),
    date = as.Date(as.vector(s$true)),
    error = as.vector(s$error),
    stringsAsFactors = FALSE
  )
  # A draw has only the events of its pathway.
  if (length(unique(s$pathway)) > 1L) {
    out <- out[!is.na(out$date), , drop = FALSE]
  }
  return(out)
}

#' Summarise draws of the true dates
#'
#' Gives one row per person and event from the draws of
#' [epidisttree_date_draws()]. Filter the draws first to summarise some
#' people. Keep every event of a person whose pathway is unknown, as
#' `p_happened` is a share of the draws given.
#'
#' The true date of a recorded event is summarised over every draw. That of
#' an unrecorded event is summarised over the draws in which it has happened
#' by `obs_date`, so read it as the date given that it has happened. An
#' event that has happened in no draw has missing dates.
#' @param draws Output of [epidisttree_date_draws()].
#' @param obs_date The date the line list was extracted, or the name of a
#'   column of `draws` with a date for each person. `NULL`, the default, and
#'   `Inf` set no date, so an event in the future counts as happened.
#' @param probs Probabilities of the quantiles to return.
#' @param thresholds Three increasing values of `p_error`, at or above which
#'   a recorded date is labelled a possible, a likely and a highly likely
#'   error in `status`. The defaults are a 5%, a 50% and a 95% chance that
#'   the date is wrong, as in `chronofix`. They only set the label, and
#'   change neither the fit nor the draws.
#' @return A `tibble` with one row per person and event, with columns
#'   - any other columns of `draws` that have one value for each person and
#'     event, such as covariates, less any named as a column below;
#'   - `.row`, `id`, `pathway`, `event` and `recorded`, as in the draws.
#'     `pathway` is `NA` for a person whose pathway differs between draws;
#'   - `p_error`, the probability that the recorded date is wrong, `NA` for
#'     an unrecorded event;
#'   - `p_happened`, the probability that the event has happened by
#'     `obs_date`, or that it happens at all when there is no `obs_date`;
#'   - `median` and `mean`, of the true date. The mean is a `Date` that can
#'     hold a fraction of a day, which `as.numeric()` shows and printing does
#'     not;
#'   - a column for each of `probs`, named as `posterior` names them, such as
#'     `q2.5`. The median and quantiles are always dates in the draws;
#'   - `status`, a label that depends only on `p_error` and `p_happened`.
#'     For a recorded date it is `"Correct"`, when `p_error` is below every
#'     threshold, `"Possible error"`, `"Likely error"` or
#'     `"Highly likely error"`. For an unrecorded event it is
#'     `"Not yet happened"` when `p_happened` is below 0.5, and
#'     `"Imputed missing"` otherwise.
#' @family postprocess
#' @examples
#' draws <- data.frame(
#'   .row = 1, .draw = 1:4, id = "a", pathway = "all", event = "onset",
#'   recorded = as.Date("2025-01-20"),
#'   date = as.Date("2025-01-01") + c(1, 2, 2, 19),
#'   error = c(TRUE, TRUE, TRUE, FALSE)
#' )
#' epidisttree_summarise_dates(draws)
#' # Call a date a likely error only from an 80% chance that it is wrong.
#' epidisttree_summarise_dates(draws, thresholds = c(0.05, 0.8, 0.95))
#' @export
epidisttree_summarise_dates <- function(draws, obs_date = NULL,
                                        probs = c(0.025, 0.975),
                                        thresholds = c(0.05, 0.5, 0.95)) {
  .edt_assert_date_draws(draws)
  assert_numeric(probs, lower = 0, upper = 1, any.missing = FALSE)
  assert_numeric(
    thresholds,
    lower = 0, upper = 1, len = 3, any.missing = FALSE, sorted = TRUE
  )
  draws <- as.data.frame(draws)
  day <- as.numeric(draws$date)
  # A missing date is an event that does not happen in that draw.
  happened <- !is.na(day) & day <= .edt_summary_obs(draws, obs_date)
  used <- !is.na(day) & (happened | !is.na(draws$recorded))
  n_draw <- length(unique(draws$.draw))
  key <- paste(draws$.row, draws$event)
  key <- factor(key, levels = unique(key))
  groups <- unname(split(seq_along(key), key))
  over <- function(fun) {
    return(vapply(groups, fun, numeric(1)))
  }
  dates <- function(fun) {
    return(as.Date(over(function(i) {
      x <- day[i[used[i]]]
      return(if (length(x) > 0) fun(x) else NA_real_)
    })))
  }
  quantile_date <- function(prob) {
    return(dates(function(x) {
      return(stats::quantile(x, prob, type = 1, names = FALSE))
    }))
  }

  out <- draws[!duplicated(key), , drop = FALSE]
  first <- which(!duplicated(key))[as.integer(key)]
  ids <- c(".row", "id", "pathway", "event", "recorded")
  other <- setdiff(
    names(draws), c(ids, ".chain", ".iteration", ".draw", "date", "error")
  )
  constant <- vapply(draws[other], function(x) {
    return(identical(x, x[first]))
  }, logical(1))
  covariates <- out[other[constant]]
  out <- out[ids]
  paths <- unique(draws[c(".row", "pathway")])
  out$pathway[out$.row %in% paths$.row[duplicated(paths$.row)]] <- NA
  out$p_error <- over(function(i) {
    return(if (all(is.na(draws$error[i]))) {
      NA_real_
    } else {
      mean(draws$error[i], na.rm = TRUE)
    })
  })
  out$p_happened <- over(function(i) sum(happened[i])) / n_draw
  out$median <- quantile_date(0.5)
  out$mean <- dates(mean)
  out[paste0("q", 100 * probs)] <- lapply(probs, quantile_date)
  out$status <- .edt_status(out, thresholds)
  out <- .edt_add_strata(out, covariates, seq_len(nrow(out)))
  return(tibble::as_tibble(out))
}

#' Check that a data frame has the columns of draws of the true dates
#' @param draws A data frame.
#' @return `NULL`, invisibly. It aborts when a column is missing.
#' @keywords internal
.edt_assert_date_draws <- function(draws) {
  assert_data_frame(draws)
  assert_names(
    names(draws),
    must.include = c(
      ".row", ".draw", "id", "pathway", "event", "recorded", "date", "error"
    )
  )
  return(invisible(NULL))
}

#' Observation date of each row of draws of the true dates
#' @inheritParams epidisttree_summarise_dates
#' @return Days since 1970-01-01, `Inf` for none, with one value or one for
#'   each row of `draws`.
#' @keywords internal
.edt_summary_obs <- function(draws, obs_date) {
  return(.edt_obs_days(obs_date %||% Inf, draws))
}

#' Status of each date, following `chronofix_linelist()`
#' @param x Output of [epidisttree_summarise_dates()], without `status`.
#' @param thresholds As in [epidisttree_summarise_dates()].
#' @return A character vector.
#' @keywords internal
.edt_status <- function(x, thresholds) {
  status <- rep("Correct", nrow(x))
  unrecorded <- is.na(x$recorded)
  status[unrecorded] <- "Imputed missing"
  status[unrecorded & x$p_happened < 0.5] <- "Not yet happened"
  pe <- x$p_error
  status[!unrecorded & pe >= thresholds[1]] <- "Possible error"
  status[!unrecorded & pe >= thresholds[2]] <- "Likely error"
  status[!unrecorded & pe >= thresholds[3]] <- "Highly likely error"
  return(status)
}
