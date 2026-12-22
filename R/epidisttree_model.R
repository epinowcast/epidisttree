# A missing date is stored as this in the `edt_d*` columns, so they stay
# integer and can be passed to Stan.
.edt_missing_date <- -100000L

#' Prepare a multi-event line list for the `epidisttree` model
#'
#' Converts a line list with one row per individual and one date column per
#' event into an `epidist_tree_model` object for [epidist::epidist()].
#'
#' Individuals with no recorded date are dropped, as they cannot appear in a
#' line list.
#'
#' Every row has an observation time, as in
#' [epidist::as_epidist_marginal_model()].
#' By default it is the latest recorded date.
#' - An unrecorded event is missing, with probability `pmiss`, or has not
#'   happened by the observation time.
#' - Recorded dates must be on or before the observation time.
#' - This corrects the right censoring of every delay.
#' - Each likelihood is conditioned on at least one recorded date.
#' - With `entry`, each likelihood is also conditioned on the entry event
#'   having happened by the observation time, which corrects right
#'   truncation. Use it for a line list defined by a later event, such as
#'   hospital admission.
#' - Use `obs_date = Inf` to fit without right censoring or truncation.
#'
#' Each delay has its own maximum. By default it is `obs_time_threshold`
#' times the 95th percentile of the delay between recorded dates, plus one
#' day. [epidist::as_epidist_marginal_model()] treats observation times
#' beyond `obs_time_threshold` times the longest delay as having no
#' truncation. The 95th percentile is used in place of the longest delay so
#' that a few wrong dates
#' do not set it. Wrong dates can still be common enough to reach that
#' percentile. A wrong date falls anywhere in the window, so it makes a
#' delay negative about as often as it makes it long, while a true delay is
#' never negative. So each negative recorded delay is taken to stand for one
#' long delay from a wrong date. The percentile is then taken without as
#' many of the longest recorded delays as there are negative ones, unless
#' negative delays are at least as many as the others. A line list with no
#' negative delays keeps all of its long delays, as these are then more
#' likely to be true. A delay with no recorded pair of dates takes
#' the largest
#' maximum of the others.
#'
#' With a finite `obs_date`, delays still to be recorded are cut short. So
#' the 95th percentile is a Kaplan-Meier estimate from the same recorded
#' delays, less the longest as above, in which each row still waiting for
#' the later date of a delay is censored at the days it has been followed, to
#' `obs_date` or to its last contact date if that is earlier.
#' A row is waiting only if every pathway it may take reaches the event and
#' no event after it is recorded. A row waiting longer than the delay's
#' maximum is taken to have a missing date, and the maximum depends on the
#' percentile, so the two are iterated until they settle. A date missing
#' for good on a row followed less than the maximum is also read as still
#' to come, so the estimate errs high. If fewer than 20 delays are
#' recorded, or the estimate does not reach the 95th percentile, the
#' percentile comes from the recorded delays alone, with a warning naming
#' the delay. With an `entry` event after the root, the line list holds only
#' those whose entry event has happened, so the delays up to it are cut
#' short with no row waiting for them. The estimate cannot allow for that,
#' and a warning says so.
#'
#' This default is a heuristic. Delays longer than their maximum less one
#' day are read as wrong dates. So set `max_delay` for any delay you
#' expect to be longer than the line list shows. A value for each delay lets
#' you raise one delay without slowing the others. Lower a value to fit
#' faster.
#'
#' A row is treated as not censored, as
#' [epidist::as_epidist_marginal_model()] treats a row as not truncated,
#' when its observation time is at least its pathway's longest possible
#' delay after its latest recorded date. That delay is the longest sum along
#' a path of each delay's `max_delay` less one day. A message reports how
#' many rows this applies to. Unlike `epidist`, `obs_time_threshold` scales each
#' delay's 95th percentile rather than the longest delay, and each delay is
#' also capped at its `max_delay` because the likelihood sums over a daily
#' grid. So treating these rows as not censored does not change the
#' likelihood.
#'
#' Every event shares one error probability, `perror`, and one missingness
#' probability, `pmiss`. Each event adds an offset to each on the logit
#' scale, named `perror` or `pmiss` followed by the lower case letters of the
#' event name (for example `pmissonset` and `perrordeath`). The probability
#' for an event is `inv_logit(pmiss + pmiss<event>)`. The `perror` and
#' `pmiss` formulas apply to every event. An offset's formula adds terms for
#' its event alone. For example, `brms::bf(mu ~ 1, pmiss ~ site,
#' pmisshosp ~ age)` gives the missingness of every event a site effect and
#' adds an age effect for hospitalisation alone. Every offset is fixed at
#' `0` unless the `formula` of [epidist::epidist()] names it. Events are
#' often missing at different rates, and a shared `pmiss` then reads
#' the extra unrecorded dates of the most often missing event as not yet
#' happened, which lengthens the delays into it. Free that event's offset
#' when this is likely.
#' A pathway with a single event cannot inform `pmiss`, so its prior alone
#' sets it there.
#'
#' A row whose pathway is not known, such as a case whose outcome is not yet
#' recorded, has several possible pathways. Its likelihood mixes over them,
#' each weighted by its probability. The pathway probabilities are a softmax
#' with the first pathway as reference: each later pathway has a parameter,
#' `ppath` followed by the lower case letters of its name, with a
#' `brms` formula, intercept-only by default. They are in the model when some
#' row has several possible pathways, or when the formula names one, and
#' [epidisttree_pathway_draws()] returns them. A covariate derived from the
#' pathway, such as the outcome, is constant within each pathway among the
#' rows whose pathway is known, and may enter any term of any parameter. Each
#' individual then has a row for each pathway in the fit.
#'
#' An individual's likelihood sums over its rows, so a slice of `reduce_sum`
#' must hold all of them.
#' The rows are laid out in equal blocks of whole individuals, and `threads`
#' sets the grainsize to the block size (a larger one is rounded up to whole
#' blocks) with the static partitioner, so every slice is whole blocks.
#' Threading helps line lists of several thousand patterns and slows small
#' ones.
#'
#' With open pathways, the missingness of an event that only some pathways
#' have is confounded with the pathway probabilities. A row with neither
#' outcome recorded could be a death with its date missing, or a recovery
#' with its date missing. So the pathway probabilities and an offset for
#' each outcome cannot all be estimated: free at most one outcome's offset,
#' such as `pmissdeath ~ 1`, and let the other share `pmiss` with the events
#' every pathway has. Where both outcomes may be missing at their own
#' rates, give one offset an informative prior, or add a column that flags
#' how the outcome was followed up and use it in the `pmiss` formula.
#'
#' When every row has `obs_date = Inf`, an unrecorded event can only be
#' missing. The `pmiss` terms then do not depend on the true dates, so
#' `pmiss` cannot move the delays, `perror` or the imputed dates. It is then
#' fixed and leaves the model, unless the formula names it or one of its
#' offsets, for example `brms::bf(mu ~ 1, pmiss ~ 1)` or
#' `brms::bf(mu ~ 1, pmisshosp ~ 1)`. When pathways differ in length, the
#' pathway probabilities still need it, as each pathway leaves its own
#' number of events unrecorded, so it is estimated whenever they are in the
#' model.
#'
#' The root event falls in the *root window*, from `date_min` to the latest
#' finite observation time, or to the latest recorded date if that is later.
#' For a row with `obs_date = Inf` the root window instead ends at the latest
#' first recorded date of such rows that another date of the same row
#' supports, or at the latest first recorded date when no row has one. A
#' date supports another when both can be right with every delay below its
#' `max_delay`. Wrong dates can still fall up to the latest recorded date.
#' A row whose only recorded date is after the end of the root window can
#' have its date read as wrong when it is right.
#'
#' By default (`primary = "curve"`) the root's date follows a curve over the
#' root window. The log of the curve is the distributional parameter
#' `lroot`, a smooth in `root_day`, the day of the window counted from zero.
#' Its default formula is `lroot ~ s(root_day, k = 4)`, with a
#' `normal(0, 1)` prior on the smooth's standard deviation (`sds`). This lets
#' the growth rate change over the window, but slowly, and keeps the fit
#' fast. The whole formula can be replaced through the `formula` of
#' [epidist::epidist()]. Fewer knots give a smoother curve, for example
#' `brms::bf(mu ~ 1, lroot ~ s(root_day, k = 3))`. For an outbreak that
#' changes faster, raise `k`, for example
#' `brms::bf(mu ~ 1, lroot ~ s(root_day, k = 10))`, or loosen the prior with
#' `brms::prior(normal(0, 2), class = "sds", dpar = "lroot")`. The `lroot`
#' formula takes any term `brms` allows for a distributional parameter, such
#' as `t2()`, `gp(root_day, k = 10)`, `poly(root_day, 2)` or a linear trend.
#' It can also read covariates, for example `s(root_day, by = site)` or
#' `(1 | site)`, which give one curve per value of `site`. A window of
#' one to three days is too short for a curve, so the prior is then flat, as
#' with `primary = "uniform"`. Each curve is normalised over the window, so
#' only its shape is estimated. A fixed curve,
#' for example from `epinowcast` or `EpiNow2`, can be given instead with
#' `root_curve`. A curve adds one row per day of the window for each of its
#' values, with no individuals, to the data `brms` sees. They add nothing to
#' the likelihood, and `loo()` and `pp_check()` leave them out.
#'
#' To compare fits, [loo::loo()] works for every model. [brms::kfold()] and
#' [brms::reloo()] refit the model without some rows. They work with
#' `primary = "uniform"` or `"expgrowth"`, or a curve given as `root_curve`.
#' They stop with an error for a fit with an estimated root curve, the
#' default, or with a covariate that follows the pathway in a formula other
#' than those of the pathway probabilities.
#'
#' `epidisttree` computes the curve in Stan from the code `brms` writes for
#' the `lroot` formula, as `brms` has no interface for a distributional
#' parameter's predictor on chosen rows. The parser is tested with `brms`
#' 2.23.0 and checked weekly against its development version. A formula whose
#' code it does not recognise stops with an error that names the `brms`
#' version and the formula.
#'
#' The default priors are on the link scale of each parameter.
#' - Delay parameters take `epidist`'s family priors. Any it leaves out take
#'   `normal(1.5, 1)` for the location and `normal(0, 1)` otherwise.
#' - `perror`: `normal(-3, 1)`.
#' - `errorscale` and `errorsd`, with an error kernel: `normal(log(3), 0.5)`.
#' - Each mixing weight of an error mixture: `logistic(0, 1)`, as in `brms`.
#' - `pmiss`, when some row is censored or the formula names it:
#'   `normal(-2, 1.5)`.
#' - Each `perror<event>` and `pmiss<event>` offset named by the formula:
#'   `normal(0, 1)`, which shrinks the event towards the shared value.
#' - Each `ppath<pathway>` intercept, when the pathway probabilities are in
#'   the model: `logistic(0, 1)`, which with two pathways is uniform on the
#'   probability of the second.
#' - `pgrowth`: `normal(0, 0.25)`, as in `epidist`.
#' - The standard deviation of the root curve smooth: `normal(0, 1)`.
#'
#' See them with [epidist::epidist_prior()] and change them with the `prior`
#' argument of [epidist::epidist()].
#'
#' @param data A data frame with one row per individual.
#' @param delays A [epidisttree_delays()] object.
#' @param pathway Optional name of a column giving each individual's
#'   pathway. Its values must match the pathways in `delays`. A list-column
#'   gives each individual's possible pathways, and `NA` means any pathway.
#'   Recorded events narrow them. See Details. The column is kept, so it can
#'   also be used in formulas.
#' @param obs_date The date the line list was extracted, or the name of a
#'   column of per-row extraction dates. `NULL` (the default) uses the latest
#'   recorded date. `Inf`, for all rows or for some rows of a column, is no
#'   right censoring or truncation. As in [epidist::as_epidist_linelist_data()],
#'   `obs_date` is a date. See Details.
#' @param last_contact Optional name of a column of per-row dates. The last
#'   contact date is the last day a person's events can be recorded. It is
#'   for follow-up data, where a person can leave contact before `obs_date`.
#'   Events can still happen after it, but they are not recorded. An
#'   unrecorded event after it may or may not have happened, so it says
#'   nothing about the delays. An unrecorded event on or before it is
#'   missing or has not happened, as for any row. Every recorded date must be
#'   on or before it, and one after it is an error. The exception is the root
#'   event when `entry` is not given, as it then puts the person in the line
#'   list. A date known to a range counts by its first day. A wrong record is
#'   of an event that happened by the last contact date, and its date falls on
#'   a day up to it. This does not hold for a wrong record of `entry`, or of
#'   the root event when `entry` is not given. That event only needs to have
#'   happened by `obs_date`, and its wrong date falls on any day of the
#'   window. `NA` in a row, and `NULL` (the default), censors the row at its
#'   `obs_date`. Entry into the line list is still truncated at `obs_date`,
#'   as only people in the line list have a last contact date. The last contact
#'   date must depend only on recorded information, such as a recorded date.
#'   It must not depend on when unrecorded events happened, or the delays are
#'   biased. It must be on or before the row's `obs_date`, and on or after
#'   its first recorded date and the recorded date of `entry`. A row censored
#'   before its `obs_date` does not share its calculations with other rows,
#'   so a column of distinct last contact dates is slower to fit.
#' @param upper Optional named character vector giving, for some events, the
#'   name of a column of the last day of an interval. By default an event
#'   takes the column `<event>_upr` if `data` has one, as `epidist` names
#'   the upper bound of an interval. The event's own column is then the first
#'   day. An event known only to a range of days, such as a week of onset,
#'   has its first and last day in the two columns. `NA` in the last day
#'   column, or a last day equal to the first, is a single date. The last
#'   day is included in the interval, so it must be on or after the first.
#'   A last day after the row's `obs_date` is set to it, with a message.
#'   See Details.
#' @param date_min The earliest date an erroneous date can take, and the
#'   first day of the root window (see Details). Defaults to the earliest
#'   day any row's root can fall on, or the earliest recorded date if that is
#'   earlier. A row with a recorded root has it on that date. A row without
#'   one has its root on or after each recorded date less the longest sum of
#'   maximum delays along the path to that event. Erroneous dates are
#'   uniform over `date_min` to the row's observation time, or to the latest
#'   recorded date when that is `Inf`. So the default range of wrong dates
#'   depends on the maximum delays and on rows with an unrecorded root. Set
#'   `date_min` to the outbreak start when it is known.
#' @param max_delay Maximum length of each delay in days. A delay is
#'   truncated to `0` to `max_delay - 1` days. One number for every delay,
#'   or a vector named by the delay names of `delays` with one for each.
#'   `NULL` (the default) sets each from its recorded delays, allowing for
#'   delays the observation date cuts short (see Details). Give it to set
#'   each maximum yourself. It also sets when a row is treated as not
#'   censored (see Details). A message counts the recorded delays of
#'   `max_delay` days or more. The model takes at least one of the two dates
#'   of each to be wrong. Raise `max_delay` if a delay can truly be that
#'   long, and leave it if such a delay must be a wrong date.
#' @param obs_time_threshold Ratio of the default `max_delay` of each delay
#'   to the 95th percentile of its recorded delays, where the argument of
#'   the same name in [epidist::as_epidist_marginal_model()] scales the
#'   longest delay. Must be finite and at least 1.
#'   Default is 2. Through the default `max_delay` it also sets when a row
#'   is treated as not censored (see Details). Not used when `max_delay`
#'   is given.
#' @param entry Optional name of the event that puts an individual in the line
#'   list. It must be in every pathway. `NULL` (the default), or the name of
#'   the root event, conditions each individual on at least one recorded date
#'   on or before the observation time. This suits a line list that adds
#'   events as they are reported. Name a later event, such as `"hosp"`, for a
#'   line list defined by that event.
#' @param primary The distribution of each primary event within its day, and
#'   the prior on the date of the root event. `"curve"` (the default) is
#'   uniform within the day, with a smooth root curve over calendar time as
#'   the prior on the root's date. `"uniform"` is uniform within the day
#'   with a flat prior on the root's date, the prior of `chronofix`.
#'   `"expgrowth"` adds the growth rate `pgrowth` as a distributional
#'   parameter for both. See Details.
#' @param root_curve Optional fixed root curve, a data frame with columns
#'   `date` and `incidence` covering every day of the root window, for
#'   example from `epinowcast` or `EpiNow2`. It replaces the smooth curve of
#'   `primary = "curve"`, so `primary` must be `"curve"`. See Details.
#' @param quad_nodes Number of Gauss-Legendre nodes for the time within its
#'   day of an event whose time is shared by two or more delays. A recorded
#'   event is pinned to its day, so the nodes matter for an unrecorded event
#'   with recorded dates on at least two sides of it. Its delays are then
#'   integrated over its time rather than over each delay's own. The
#'   default `1` keeps the daily delay pmfs for every event. Set `5` to
#'   remove the downward bias in the delay sds that independent daily
#'   delays give when such events are common. It is slower, as each
#'   gradient takes roughly 20 to 30 times longer at 5 nodes on the Ebola
#'   data.
#' @param id Optional name of an identifier column, carried through.
#' @param ... Arguments passed to the method for `data`.
#' @return A data frame of class `epidist_tree_model`.
#' @family epidisttree_model
#' @export
#' @examples
#' delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
#' ll <- data.frame(
#'   onset = as.Date(c("2025-01-01", NA)),
#'   report = as.Date(c("2025-01-04", "2025-01-06")),
#'   hosp = as.Date(c(NA, "2025-01-05"))
#' )
#' # A few rows give too few delays for a default `max_delay`, so set it
#' # Observed up to the latest recorded date
#' as_epidist_tree_model(ll, delays, max_delay = 10)
#' # Observed up to a later date
#' as_epidist_tree_model(
#'   ll, delays,
#'   obs_date = as.Date("2025-01-10"), max_delay = 10
#' )
#' # No right censoring or truncation
#' as_epidist_tree_model(ll, delays, obs_date = Inf, max_delay = 10)
as_epidist_tree_model <- function(data, ...) {
  UseMethod("as_epidist_tree_model")
}

#' @rdname as_epidist_tree_model
#' @export
as_epidist_tree_model.default <- function(data, ...) {
  return(cli_abort(
    "{.arg data} must be a data frame with one row per individual, not
    {.cls {class(data)}}."
  ))
}

#' Check that a root curve goes with the curve root prior
#' @param root_curve `NULL` or a data frame.
#' @param primary The root prior.
#' @return `NULL`, called for its error.
#' @keywords internal
.edt_check_root_curve <- function(root_curve, primary) {
  assert_data_frame(root_curve, null.ok = TRUE)
  if (!is.null(root_curve) && primary != "curve") {
    cli_abort(
      "{.arg root_curve} replaces the curve of {.code primary = \"curve\"},
      so it needs that {.arg primary}."
    )
  }
  return(invisible(NULL))
}

#' Tell the user which rows are treated as not censored
#' @param out The model columns from [.edt_model_columns()].
#' @param g Pathway of each row.
#' @param st The tree structure.
#' @param max_delay The maximum delays.
#' @return `NULL`, called for its message.
#' @keywords internal
.edt_inform_uncensored <- function(out, g, st, max_delay) {
  dmat <- as.matrix(out[paste0("edt_d", seq_along(st$events))])
  uncensored <- .edt_row_far(dmat, g, out$edt_tobs, st, max_delay) > 0L &
    !.edt_is_inf(out$edt_tobs) & out$edt_tcens >= out$edt_tobs
  if (any(uncensored)) {
    msg <- c(
      "Treating {sum(uncensored)} row{?s} as not censored, as their
      observation time is at least their pathway's longest possible delay
      after their latest recorded date.",
      "This does not change the likelihood, as no delay is longer than its
      {.arg max_delay}.",
      "Raise {.arg max_delay} to treat fewer rows this way."
    )
    cli_inform(stats::setNames(msg, rep("i", 3)))
  }
  return(invisible(NULL))
}

#' Count the recorded delays over their maximum
#'
#' A delay counts when both its dates are recorded and it is part of every
#' pathway the row may have, as another pathway could otherwise explain the
#' dates. The delay between two ranges of days is the shortest it can be.
#' @param data The model columns, with the attributes of an
#'   `epidist_tree_model`.
#' @param limit The shortest delay in days that is over, one for each delay.
#' @return A data frame with one row per delay: its `name`, the number `n`
#'   over, the number `recorded` and the `longest`, `NA` with none over.
#' @keywords internal
.edt_over_max <- function(data, limit) {
  st <- attr(data, "structure")
  first <- .edt_model_dates(data)
  first[first == .edt_missing_date] <- NA
  last <- .edt_model_dates(data, "edt_u")
  last[last == .edt_missing_date] <- NA
  each <- lapply(seq_along(limit), function(k) {
    # The end of the delay in each pathway, 0 for one without it.
    ends <- apply(st$pdelay == k, 1, function(x) match(TRUE, x, nomatch = 0L))
    without <- sum(2L^(which(ends == 0L) - 1L))
    rows <- which(bitwAnd(data$edt_paths, as.integer(without)) == 0L)
    g <- data$edt_pathway[rows]
    to <- ends[g]
    from <- st$parent[cbind(g, to)]
    gap <- first[cbind(rows, to)] - last[cbind(rows, from)]
    gap <- gap[!is.na(gap)]
    over <- gap[gap >= limit[k]]
    return(data.frame(
      n = length(over), recorded = length(gap),
      longest = if (length(over) > 0) max(over) else NA_real_
    ))
  })
  return(cbind(name = names(limit), do.call(rbind, each)))
}

#' Say how many recorded delays are over their maximum
#' @inheritParams .edt_over_max
#' @param allowed Days a recorded delay can reach past `max_delay - 1` and
#'   still be possible. It is 1 for the latent model, which cuts the time
#'   between two events at `max_delay`, so their days can be `max_delay`
#'   apart.
#' @return `NULL`, called for its message.
#' @keywords internal
.edt_inform_over_max <- function(data, allowed = 0L) {
  max_delay <- attr(data, "max_delay")
  over <- .edt_over_max(data, max_delay + allowed)
  over$max_delay <- unname(max_delay)
  over <- over[over$n > 0, , drop = FALSE]
  if (nrow(over) == 0) {
    return(invisible(NULL))
  }
  items <- sprintf(
    "{.val %s}: %d of %d recorded, longest %d day%s, {.arg max_delay} %d.",
    over$name, over$n, over$recorded, as.integer(over$longest),
    ifelse(over$longest == 1, "", "s"), over$max_delay
  )
  reach <- if (allowed > 0L) "longer than" else "at or over"
  cli_inform(c(
    "Some recorded delays are {reach} their {.arg max_delay}, so the model
    takes at least one of the two dates of each to be wrong.",
    stats::setNames(items, rep("*", length(items))),
    i = "Raise {.arg max_delay} for a delay that can truly be this long.
    Judge that from what is known about the delay, as the longest recorded
    value may itself come from a wrong date."
  ), class = "epidisttree_over_max_delay")
  return(invisible(NULL))
}

#' Set the attributes of the model data
#' @inheritParams as_epidist_tree_model
#' @param out The model columns.
#' @param st The tree structure.
#' @param win The root window from [.edt_root_window()].
#' @param paths Bit mask of each row's possible pathways.
#' @return `out` with the attributes of an `epidist_tree_model`.
#' @keywords internal
.edt_model_attrs <- function(out, delays, st, win, max_delay, entry, primary,
                             quad_nodes, paths, root_curve) {
  attr(out, "delays") <- delays
  attr(out, "structure") <- st
  attr(out, "obs_date") <- as.Date(win$end)
  attr(out, "date_min") <- as.Date(win$start)
  attr(out, "max_delay") <- max_delay
  attr(out, "entry") <- entry
  attr(out, "primary") <- primary
  attr(out, "quad_nodes") <- quad_nodes
  # Whether some row has more than one possible pathway.
  attr(out, "edt_open") <- any(bitwAnd(paths, paths - 1L) > 0L)
  if (primary == "curve") {
    attr(out, "edt_W") <- as.integer(win$root_end - win$start + 1L)
  }
  if (!is.null(root_curve)) {
    attr(out, "root_lq") <- .edt_fixed_curve(
      root_curve, win$start, win$root_end
    )
  }
  return(out)
}

#' @rdname as_epidist_tree_model
#' @export
as_epidist_tree_model.data.frame <- function(
  data,
  delays,
  pathway = NULL,
  obs_date = NULL,
  date_min = NULL,
  max_delay = NULL,
  obs_time_threshold = 2,
  entry = NULL,
  primary = c("curve", "uniform", "expgrowth"),
  root_curve = NULL,
  id = NULL,
  quad_nodes = .edt_default_nodes,
  last_contact = NULL,
  upper = NULL,
  ...
) {
  if (...length() > 0) {
    cli_abort("unused argument{?s} {.arg {names(list(...))}}.")
  }
  assert_data_frame(data, min.rows = 1)
  assert_class(delays, "epidisttree_delays")
  assert_number(obs_time_threshold, lower = 1, finite = TRUE)
  assert_count(quad_nodes, positive = TRUE)
  quad_nodes <- as.integer(quad_nodes)
  assert_character(primary)
  primary <- match.arg(primary)
  .edt_check_root_curve(root_curve, primary)
  st <- .edt_delay_structure(delays)
  .edt_offset_dpars(st$events)
  entry <- .edt_check_entry(entry, st)
  assert_names(names(data), must.include = st$events)
  date_mat <- .edt_date_matrix(data, st$events)
  upper <- .edt_upper_columns(data, st$events, upper)
  upper_mat <- .edt_upper_matrix(data, upper, date_mat, obs_date)
  resolved <- .edt_resolve_pathway(data, pathway, st, date_mat)
  g <- resolved$g
  paths <- resolved$paths
  if (!is.null(pathway)) {
    # Formulas see each row's first possible pathway.
    data[[pathway]] <- st$pathways[g]
  }
  n_obs <- rowSums(!is.na(date_mat))
  if (any(n_obs == 0)) {
    cli_inform(
      "Dropping {sum(n_obs == 0)} row{?s} with no recorded dates."
    )
  }
  keep <- n_obs > 0
  data <- data[keep, , drop = FALSE]
  date_mat <- date_mat[keep, , drop = FALSE]
  upper_mat <- upper_mat[keep, , drop = FALSE]
  g <- g[keep]
  paths <- paths[keep]
  max_delay <- if (is.null(max_delay)) {
    row_obs <- .edt_obs_time(obs_date, data, upper_mat)
    .edt_check_entry_default(entry, st, row_obs)
    .edt_default_max_delay(
      date_mat, g, st, obs_time_threshold, delays$name,
      row_obs = .edt_follow_time(last_contact, data, row_obs), paths = paths
    )
  } else {
    .edt_check_max_delay(max_delay, delays$name)
  }
  win <- .edt_root_window(
    data, date_mat, obs_date, date_min,
    min(.edt_root_first(date_mat, paths, st, max_delay)),
    paths, st, max_delay, upper_mat
  )
  if (is.null(date_min)) {
    cli_inform(c(
      "Starting the root window and the range of wrong dates on
      {.val {as.Date(win$start)}}, the earliest day a root can fall on.",
      i = "Give {.arg date_min} to start it on another day."
    ))
  }
  # The default smooth has four basis functions, so it needs four days.
  if (primary == "curve" && is.null(root_curve) &&
    win$root_end - win$start + 1L < 4L) {
    cli_inform(
      "The root window is too short for a curve, so the root prior is flat."
    )
    primary <- "uniform"
  }
  out <- .edt_model_columns(
    data, date_mat, g, win,
    smooth = primary == "curve" && is.null(root_curve),
    upper_mat = upper_mat, upper = upper
  )
  out$edt_tcens <- .edt_censor_time(
    last_contact, data, date_mat, win, out, st, entry
  )
  .edt_inform_uncensored(out, g, st, max_delay)
  out$edt_paths <- paths
  out$edt_unit <- seq_len(nrow(out))
  if (!is.null(id)) out$.id <- data[[id]]
  attr(out, "edt_pathway_col") <- pathway

  out <- .edt_model_attrs(
    out, delays, st, win, max_delay, entry, primary, quad_nodes, paths,
    root_curve
  )
  .edt_inform_over_max(out)
  out <- new_epidist_tree_model(
    .edt_set_attrs(tibble::as_tibble(out), .edt_extra_attrs(out))
  )
  epidist::assert_epidist(out)
  return(out)
}

#' Build `newdata` for the `epidisttree` model
#'
#' The `epidisttree` method of [epidist::epidist_newdata()]. It expands the
#' variables given in `...` into a grid, as [tidyr::expand()] does, and
#' copies the model's own columns from the first row of `data`, with a
#' weight `n` of one. Pass the result as `newdata` to
#' [epidisttree_prob_draws()].
#'
#' @param data An `epidist_tree_model` from
#'   [as_epidist_tree_model()].
#' @param ... Variables to expand into a grid, passed to [tidyr::expand()].
#'   Supply the variables used in the model's formulas. Supply none for an
#'   intercept-only model.
#' @return A `tibble` of `newdata` ready to predict from.
#' @family epidisttree_model
#' @method epidist_newdata epidist_tree_model
#' @importFrom epidist epidist_newdata
#' @export
#' @examples
#' delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
#' ll <- data.frame(
#'   onset = as.Date(c("2025-01-01", NA)),
#'   report = as.Date(c("2025-01-04", "2025-01-06")),
#'   hosp = as.Date(c(NA, "2025-01-05")),
#'   site = c("a", "b")
#' )
#' data <- as_epidist_tree_model(ll, delays, max_delay = 10)
#' epidist::epidist_newdata(data)
#' epidist::epidist_newdata(data, site)
epidist_newdata.epidist_tree_model <- function(data, ...) {
  out <- tidyr::expand(as.data.frame(data), ...)
  own <- c(
    ".anchor", ".obs_date", .edt_vint_cols(attr(data, "structure")),
    "edt_paths", "root_day", "y"
  )
  own <- setdiff(intersect(own, names(data)), names(out))
  for (col in own) {
    out[[col]] <- rep(data[[col]][1], nrow(out))
  }
  out$n <- 1
  return(out)
}

#' Class constructor for `epidist_tree_model` objects
#'
#' Sets the class only. [as_epidist_tree_model()] builds the columns
#' and attributes the model needs, so use it to prepare a line list. As in
#' `epidist`, the `epidist_data` class follows the model class and the
#' classes `data` already has, such as `tbl_df`, are kept.
#'
#' @param data A data frame to convert.
#' @return An object of class `epidist_tree_model` and
#'   `epidist_data`.
#' @family epidisttree_model
#' @export
#' @examples
#' delays <- epidisttree_delays("onset", "report")
#' ll <- data.frame(
#'   onset = as.Date(c("2025-01-01", "2025-01-03")),
#'   report = as.Date(c("2025-01-04", "2025-01-06"))
#' )
#' data <- as_epidist_tree_model(ll, delays, max_delay = 10)
#' # Restore the class after an operation that drops it
#' new_epidist_tree_model(as.data.frame(data))
new_epidist_tree_model <- function(data) {
  assert_data_frame(data)
  model <- "epidist_tree_model"
  class(data) <- c(
    model, "epidist_data", setdiff(class(data), c(model, "epidist_data"))
  )
  return(data)
}

#' Recorded dates of a line list as an integer matrix
#' @param data The line list.
#' @param events Event names, which are columns of `data`.
#' @return An integer matrix with one row per individual and one column per
#'   event, `NA` where unrecorded.
#' @keywords internal
.edt_date_matrix <- function(data, events) {
  date_mat <- vapply(
    lapply(data[events], as.Date), as.integer, integer(nrow(data))
  )
  return(matrix(date_mat, nrow = nrow(data), dimnames = list(NULL, events)))
}

#' The last day of each recorded date of a line list
#'
#' A date that is a single day ends on itself. An interval ends on the day
#' given in the column named by `upper`.
#' @param data The line list.
#' @param events Event names, which are columns of `data`.
#' @param upper `NULL`, or the `upper` argument of
#'   [as_epidist_tree_model()].
#' @return A named character vector of the column of last days of each event
#'   that has one. These are the columns `upper` names, and the column
#'   `<event>_upr` of any other event, if `data` has it.
#' @keywords internal
.edt_upper_columns <- function(data, events, upper) {
  if (!is.null(upper)) {
    assert_character(upper, any.missing = FALSE, names = "named")
    if (!all(names(upper) %in% events)) {
      cli_abort(
        "The names of {.arg upper} must be events of {.arg delays}, not
        {.val {setdiff(names(upper), events)}}."
      )
    }
    assert_names(unname(upper), subset.of = names(data))
  }
  default <- paste0(events, "_upr")
  names(default) <- events
  default <- default[default %in% names(data)]
  default <- default[!names(default) %in% names(upper)]
  return(c(upper, default))
}

#' The last day of each recorded date of a line list
#'
#' A date that is a single day ends on itself. An interval ends on the day
#' given in the column of its event in `upper`. A last day after the
#' observation time is set to it.
#' @param data The line list.
#' @param upper Output of [.edt_upper_columns()].
#' @param date_mat Matrix of first days from [.edt_date_matrix()].
#' @param obs_date The `obs_date` of [as_epidist_tree_model()].
#' @return An integer matrix like `date_mat` with the last day of each
#'   recorded date.
#' @keywords internal
.edt_upper_matrix <- function(data, upper, date_mat, obs_date) {
  out <- date_mat
  if (length(upper) == 0L) {
    return(out)
  }
  for (e in names(upper)) {
    last_day <- as.integer(as.Date(data[[upper[[e]]]]))
    given <- !is.na(last_day)
    if (any(given & is.na(date_mat[, e]))) {
      cli_abort(
        "Column {.val {upper[[e]]}} has a last day for a row with no first
        day of {.val {e}}."
      )
    }
    if (any(last_day[given] < date_mat[given, e])) {
      cli_abort(
        "Column {.val {upper[[e]]}} has a last day before the first day in
        column {.val {e}}."
      )
    }
    out[given, e] <- last_day[given]
  }
  if (!is.null(obs_date)) {
    row_obs <- .edt_obs_time(obs_date, data, date_mat)
    # A range ending after the observation time is cut to it, unless it
    # starts after it, which the root window reports.
    over <- out > row_obs & date_mat <= row_obs
    over[is.na(over)] <- FALSE
    if (any(over)) {
      cli_inform(
        "Setting {sum(over)} last day{?s} after {.arg obs_date} to
        {.arg obs_date}."
      )
      out[over] <- (matrix(row_obs, nrow(out), ncol(out)))[over]
    }
  }
  return(out)
}

#' Possible pathways of each individual in a line list
#'
#' Reads each individual's possible pathways from the `pathway` column. A
#' character value is one pathway and `NA` is any pathway. A list-column
#' gives a set of pathways, where `NA` or an empty element is any pathway.
#' A recorded date for an event a pathway does not have removes that
#' pathway. Checks that every pathway is in `delays` and that everyone has
#' a possible pathway left.
#' @param data The line list.
#' @param pathway `NULL` for a single pathway, or the name of the column of
#'   `data` giving each individual's pathway or possible pathways.
#' @param st The tree structure from [.edt_delay_structure()].
#' @param date_mat Matrix of recorded dates from [.edt_date_matrix()].
#' @return A list with `g`, the index in `st$pathways` of each individual's
#'   first possible pathway, and `paths`, a bitmask of their possible
#'   pathways, with bit `k - 1` for pathway `k`.
#' @keywords internal
.edt_resolve_pathway <- function(data, pathway, st, date_mat) {
  n_g <- length(st$pathways)
  if (is.null(pathway)) {
    if (n_g != 1) {
      cli_abort(paste(
        "{.arg delays} has several pathways, so {.arg pathway} must be",
        "supplied."
      ))
    }
    sets <- rep(list(st$pathways), nrow(data))
  } else {
    assert_names(names(data), must.include = pathway)
    sets <- lapply(data[[pathway]], function(x) {
      x <- as.character(unlist(x))
      if (length(x) == 0 || all(is.na(x))) {
        return(st$pathways)
      }
      return(x)
    })
  }
  unknown <- setdiff(unlist(sets), st$pathways)
  if (length(unknown) > 0) {
    cli_abort("Pathways {.val {unknown}} are not in {.arg delays}.")
  }
  # Pathway k is possible for a row if every recorded event is in it.
  recorded <- !is.na(date_mat)
  fits <- vapply(seq_len(n_g), function(k) {
    return(rowSums(recorded[, st$active[k, ] == 0L, drop = FALSE]) == 0)
  }, logical(nrow(data)))
  fits <- matrix(fits, nrow = nrow(data))
  listed <- vapply(seq_len(n_g), function(k) {
    return(vapply(sets, function(x) st$pathways[k] %in% x, logical(1)))
  }, logical(nrow(data)))
  listed <- matrix(listed, nrow = nrow(data))
  ok <- fits & listed
  none <- rowSums(ok) == 0
  if (any(none)) {
    cli_abort(c(
      "Some individuals have dates for events not in any of their possible
      pathways.",
      x = "{sum(none)} row{?s} affected."
    ))
  }
  g <- max.col(ok, ties.method = "first")
  paths <- as.integer(ok %*% (2L^(seq_len(n_g) - 1L)))
  return(list(g = g, paths = paths))
}

#' Observation times and root window of a line list
#'
#' The window runs from `date_min` to the latest finite observation time,
#' or to the latest recorded date if that is later. Wrong dates can fall on
#' any day of it. A row's root window ends at its observation time. Without
#' censoring it ends at the latest first recorded date that another date of
#' its row supports (see [.edt_supported_first()]), or at the latest first
#' recorded date when no row has one. A root falls on or before its row's
#' first recorded date unless that date is wrong. Later days hold few roots,
#' and a growing root prior puts its most mass there, so a late date that is
#' its row's only one does not move the end.
#' @param data The line list, rows with no recorded date dropped.
#' @param date_mat Matrix of recorded dates from [.edt_date_matrix()].
#' @param upper_mat Matrix of the last day of each recorded date, from
#'   [.edt_upper_matrix()].
#' @param obs_date,date_min As in [as_epidist_tree_model()].
#' @param start The first day of the window when `date_min` is `NULL`,
#'   from [.edt_root_first()]. It is the earliest day any row's root can
#'   fall on, or the earliest recorded date if that is earlier.
#' @param paths,st,max_delay As in [.edt_supported_first()].
#' @return A list with `row_obs`, each row's observation time (`Inf` for
#'   no censoring), `inf`, whether it is `Inf`, `row_end`, the last day a
#'   row's wrong dates can fall on, `row_root_end`, the end of each row's
#'   root window, `start` and `end`, the first and last days of the whole
#'   window, and `root_end`, the last day of any root window. Days are
#'   integers since the epoch.
#' @keywords internal
.edt_root_window <- function(data, date_mat, obs_date, date_min, start,
                             paths, st, max_delay, upper_mat = date_mat) {
  row_obs <- .edt_obs_time(obs_date, data, upper_mat)
  if (any(upper_mat > row_obs, na.rm = TRUE)) {
    cli_abort("Recorded dates must be on or before {.arg obs_date}.")
  }
  inf <- is.infinite(row_obs)
  last <- as.integer(max(c(row_obs[!inf], upper_mat), na.rm = TRUE))
  # By default the window starts on the earliest day a root can fall on,
  # so no root is cut off, and no later than the earliest recorded date,
  # as wrong dates fall within the window.
  first <- if (is.null(date_min)) {
    as.integer(min(start, min(date_mat, na.rm = TRUE)))
  } else {
    as.integer(as.Date(date_min))
  }
  if (first > min(date_mat, na.rm = TRUE)) {
    cli_abort(
      "{.arg date_min} must be on or before the earliest recorded date."
    )
  }
  row_end <- as.integer(ifelse(inf, last, row_obs))
  row_root_end <- row_end
  if (any(inf)) {
    first_rec <- .edt_supported_first(
      date_mat[inf, , drop = FALSE], upper_mat[inf, , drop = FALSE],
      paths[inf], st, max_delay
    )
    supported <- first_rec$supported
    row_root_end[inf] <- max(
      first_rec$day[if (any(supported)) supported else TRUE]
    )
  }
  return(list(
    row_obs = row_obs, inf = inf, row_end = row_end,
    row_root_end = as.integer(row_root_end),
    start = first, end = last, root_end = max(row_root_end)
  ))
}

#' Each row's first recorded date and whether another date supports it
#'
#' Another recorded date supports the first when both can be right on one of
#' the row's possible pathways, with every delay of that pathway shorter than
#' its maximum. The other events of the pathway are left free, so an
#' unrecorded event between the two, or one that both follow, is allowed for.
#' @param date_mat,upper_mat Matrices of the first and last day of each
#'   recorded date. The first recorded date of a row is the one with the
#'   earliest last day, as the root can fall up to that day.
#' @param paths The possible pathways of each row, as a bit for each.
#' @param st The tree structure from [.edt_delay_structure()].
#' @param max_delay Maximum delay of each delay.
#' @return A list with `day`, the last day of each row's first recorded
#'   date, and `supported`, whether another date supports it.
#' @keywords internal
.edt_supported_first <- function(date_mat, upper_mat, paths, st, max_delay) {
  lo <- ifelse(is.na(date_mat), -Inf, date_mat)
  hi <- ifelse(is.na(upper_mat), Inf, upper_mat)
  n <- nrow(lo)
  first <- max.col(-hi, ties.method = "first")
  at <- cbind(seq_len(n), first)
  supported <- rep(FALSE, n)
  for (e in seq_len(ncol(lo))) {
    pair_lo <- matrix(-Inf, n, ncol(lo))
    pair_hi <- matrix(Inf, n, ncol(lo))
    pair_lo[, e] <- lo[, e]
    pair_hi[, e] <- hi[, e]
    pair_lo[at] <- lo[at]
    pair_hi[at] <- hi[at]
    supported <- supported | (
      first != e & is.finite(hi[, e]) &
        .edt_dates_fit(pair_lo, pair_hi, paths, st, max_delay)
    )
  }
  return(list(day = as.integer(hi[at]), supported = supported))
}

#' Whether some true dates fit the range of each event
#'
#' Every delay is from `0` to its maximum delay less one. On a tree this is
#' checked leaf to root: each event's feasible true dates are an interval,
#' narrowed by its own range and by its children.
#' @param lo,hi Matrices of the first and last day each event can fall on, a
#'   row for each individual and a column for each event, infinite where
#'   there is no limit.
#' @param paths The possible pathways of each row, as a bit for each. A row
#'   fits when any of them does.
#' @param st The tree structure from [.edt_delay_structure()].
#' @param max_delay Maximum delay of each delay.
#' @param root_lo,root_hi First and last day of each row's root window.
#' @return A logical vector over the rows.
#' @keywords internal
.edt_dates_fit <- function(lo, hi, paths, st, max_delay, root_lo = -Inf,
                           root_hi = Inf) {
  dmax <- unname(max_delay)
  ok <- rep(FALSE, nrow(lo))
  for (g in seq_len(nrow(st$active))) {
    from <- lo
    to <- hi
    root <- st$order[g, 1]
    from[, root] <- pmax(from[, root], root_lo)
    to[, root] <- pmin(to[, root], root_hi)
    active <- st$active[g, ] == 1L
    for (e in rev(st$order[g, ])) {
      if (e == 0L || !active[e] || st$parent[g, e] == 0L) next
      p <- st$parent[g, e]
      span <- dmax[st$pdelay[g, e]] - 1L
      from[, p] <- pmax(from[, p], from[, e] - span)
      to[, p] <- pmin(to[, p], to[, e])
    }
    empty <- rowSums(from[, active, drop = FALSE] > to[, active, drop = FALSE])
    ok <- ok | (bitwAnd(paths, bitwShiftL(1L, g - 1L)) > 0L & empty == 0L)
  }
  return(ok)
}

#' Model columns of a line list
#'
#' Dates become days since each row's earliest recorded date (its anchor),
#' with `.edt_missing_date` where unrecorded.
#' @param data The line list, rows with no recorded date dropped.
#' @param date_mat Matrix of recorded dates from [.edt_date_matrix()].
#' @param g Pathway index of each row.
#' @param win The root window from [.edt_root_window()].
#' @param smooth Whether the root prior is a smooth curve.
#' @param upper_mat,upper The last day of each recorded date from
#'   [.edt_upper_matrix()], and the `upper` argument of
#'   [as_epidist_tree_model()], whose columns are not kept.
#' @return A data frame with the columns of `data` that are not event
#'   dates, and the model's columns.
#' @keywords internal
.edt_model_columns <- function(data, date_mat, g, win, smooth,
                               upper_mat = date_mat, upper = NULL) {
  events <- colnames(date_mat)
  out <- data[setdiff(names(data), c(events, unname(upper)))]
  anchor <- apply(date_mat, 1, min, na.rm = TRUE)
  rel <- date_mat - anchor
  out$.anchor <- as.Date(anchor)
  out$.obs_date <- as.Date(win$row_obs)
  out$edt_pathway <- g
  out$edt_tobs <- as.integer(
    ifelse(win$inf, .edt_inf_time, win$row_end - anchor)
  )
  # Unrecorded events are censored at the observation time unless
  # `as_epidist_tree_model()` gives a last contact date.
  out$edt_tcens <- out$edt_tobs
  # The first day of the row's root window.
  out$edt_tref <- as.integer(win$start - anchor)
  # Days in the row's root window.
  out$edt_win <- as.integer(win$row_root_end - win$start + 1L)
  # Days from the same start a wrong date can fall on. Without censoring
  # they run past the root window.
  out$edt_ewin <- as.integer(win$row_end - win$start + 1L)
  # Rows of individuals take the first day of the window, so they add no
  # new value of `root_day` to the smooth's basis.
  if (smooth) out$root_day <- 0L
  rel_upper <- upper_mat - anchor
  rel[is.na(rel)] <- .edt_missing_date
  rel_upper[is.na(rel_upper)] <- .edt_missing_date
  for (e in seq_along(events)) {
    out[[paste0("edt_d", e)]] <- as.integer(rel[, e])
    out[[paste0("edt_u", e)]] <- as.integer(rel_upper[, e])
  }
  out$edt_stratum <- 1L
  out$edt_curve <- 1L
  out$y <- as.integer(rowSums(!is.na(date_mat)))
  out$n <- 1
  rownames(out) <- NULL
  return(out)
}

#' Check the maximum delay of each delay
#'
#' @param max_delay One maximum delay for every delay, or a vector named by
#'   the delay names.
#' @param names The delay names.
#' @return A named integer vector with one maximum delay per delay, in the
#'   order of `names`.
#' @keywords internal
.edt_check_max_delay <- function(max_delay, names) {
  assert_integerish(
    max_delay,
    lower = 1, any.missing = FALSE, min.len = 1
  )
  if (length(max_delay) == 1L && is.null(names(max_delay))) {
    max_delay <- stats::setNames(rep(max_delay, length(names)), names)
  }
  if (!setequal(names(max_delay), names) ||
    length(max_delay) != length(names)) {
    cli_abort(c(
      "{.arg max_delay} must be one number or have one value for each
      delay, named by delay.",
      i = "The delays are {.val {names}}."
    ))
  }
  out <- as.integer(max_delay[names])
  return(stats::setNames(out, names))
}

#' Recorded delays without those likely to come from wrong dates
#'
#' A wrong date is about as likely to make a delay negative as to make it
#' long, and a true delay is never negative. So each negative delay is taken
#' to stand for one long delay from a wrong date, and as many of the longest
#' delays are dropped. With at least as many negative delays as others, the
#' recorded delays say little about which are wrong, so none is dropped.
#'
#' @param x Recorded delays in days, `NA` where a date is missing.
#' @return The non-negative delays, sorted, less as many of the longest as
#'   there are negative ones, or all of them when that would leave none.
#'   The attribute `discounted` gives how many were dropped.
#' @keywords internal
.edt_discount_wrong <- function(x) {
  x <- x[!is.na(x)]
  neg <- sum(x < 0)
  x <- sort(x[x >= 0])
  keep <- if (neg < length(x)) length(x) - neg else length(x)
  out <- x[seq_len(keep)]
  attr(out, "discounted") <- length(x) - keep
  return(out)
}

#' The 95th percentile of a delay when rows are still waiting for it
#'
#' Rows still waiting for the later date are cut short by the observation
#' date, so they count as followed up to it. The percentile is the
#' Kaplan-Meier one, taken again with the maximum delay it gives, until it
#' repeats.
#' @param x The recorded delays.
#' @param followed The days each waiting row was followed.
#' @param q95 The percentile of the recorded delays.
#' @param limit_of Function that gives the maximum delay of a percentile.
#' @param min_rows Fewest recorded delays to allow for censoring.
#' @return A list with the percentile `q95` and whether too `few` rows were
#'   followed long enough, so it is the one of the recorded delays.
#' @keywords internal
.edt_waiting_q95 <- function(x, followed, q95, limit_of, min_rows) {
  seen <- q95
  out <- NULL
  while (is.null(out)) {
    waiting <- followed[followed < limit_of(q95)]
    uncut <- .edt_km_quantile(x, waiting, 0.95)
    if (is.null(uncut) || length(x) < min_rows) {
      out <- list(q95 = seen[1], few = TRUE)
    } else if (uncut %in% seen) {
      out <- list(
        q95 = max(seen[seq(match(uncut, seen), length(seen))]), few = FALSE
      )
    } else {
      seen <- c(seen, uncut)
      q95 <- uncut
    }
  }
  return(out)
}

#' The messages and warnings of the default maximum delays
#' @param max_delay The named maximum delays.
#' @param discounted Number of the longest recorded delays left out.
#' @param filled Delays with no recorded pair, which take the largest.
#' @param few Delays set from every recorded delay, as too few rows were
#'   followed long enough.
#' @param n_values Number of recorded values of each delay.
#' @param min_rows Fewest recorded delays to allow for censoring.
#' @return `NULL`, called for its messages.
#' @keywords internal
.edt_max_delay_messages <- function(max_delay, discounted, filled, few,
                                    n_values, min_rows) {
  delay_names <- names(max_delay)
  each <- paste0(delay_names, " = ", max_delay, collapse = ", ")
  msg <- "Using {.arg max_delay} of {each} days, set from the recorded
    delays. Give {.arg max_delay} to change them, and lower them to fit
    faster."
  if (discounted > 0) {
    msg <- c(msg, i = "{discounted} of the longest recorded delay{?s}
      {?is/are} left out, as negative delays show that wrong dates likely
      give some of them.")
  }
  if (length(filled) > 0) {
    msg <- c(msg, i = "No pair of dates is recorded for {.val {filled}}, so
      {?it takes/they take} the largest of the others.")
  }
  cli_inform(msg)
  sparse <- delay_names[n_values > 0L & n_values < min_rows]
  if (length(sparse) > 0) {
    cli_warn(c(
      "The default {.arg max_delay} of {.val {sparse}} comes from fewer than
      {min_rows} recorded delays.",
      i = "A few delays give a poor estimate of the longest delay. Give
      {.arg max_delay} to set it yourself."
    ), class = "epidisttree_few_delays")
  }
  if (length(few) > 0) {
    cli_warn(c(
      "Too few rows were followed long enough to set the default
      {.arg max_delay} of {.val {unique(few)}} from delays the observation
      date cannot cut short, so it is set from every recorded delay.",
      i = "Delays still to be recorded may be longer. Give {.arg max_delay}
      to set it yourself."
    ))
  }
  return(invisible(NULL))
}

#' Default maximum delay of each delay from the recorded delays
#'
#' As described in [as_epidist_tree_model()].
#'
#' @param date_mat Matrix of recorded dates as integers, one column per
#'   event.
#' @param g Pathway of each row.
#' @param st The tree structure from [.edt_delay_structure()].
#' @param obs_time_threshold Ratio of the maximum delay to the 95th
#'   percentile of the recorded values of each delay.
#' @param names The delay names.
#' @param row_obs Time each row was followed, its observation time or its
#'   last contact date if that is earlier, `Inf` where rows are not
#'   censored. `NULL` takes every row as not censored.
#' @param paths Bit mask of each row's possible pathways. `NULL` takes the
#'   pathway `g` only.
#' @param min_rows Fewest recorded delays to allow for censoring.
#' @return A named integer vector with one maximum delay per delay.
#' @keywords internal
.edt_default_max_delay <- function(date_mat, g, st, obs_time_threshold,
                                   names, row_obs = NULL, paths = NULL,
                                   min_rows = 20L) {
  if (is.null(row_obs)) row_obs <- rep(Inf, nrow(date_mat))
  if (is.null(paths)) paths <- 2L^(g - 1L)
  limit_of <- function(q95) {
    return(as.integer(ceiling(obs_time_threshold * q95) + 1))
  }
  longest <- rep(NA_real_, length(names))
  discounted <- 0L
  few <- character(0)
  n_values <- rep(0L, length(names))
  for (e in seq_along(st$events)) {
    rows <- which(st$parent[cbind(g, e)] > 0L)
    p <- st$parent[cbind(g[rows], e)]
    first <- date_mat[cbind(rows, p)]
    delay <- date_mat[cbind(rows, e)] - first
    # Days each row was followed from the start of the delay.
    followed <- row_obs[rows] - first
    k <- st$pdelay[cbind(g[rows], e)]
    for (kk in unique(k)) {
      of_k <- k == kk & !is.na(first)
      x <- .edt_discount_wrong(delay[of_k])
      if (length(x) == 0) next
      n_values[kk] <- n_values[kk] + length(x)
      discounted <- discounted + attr(x, "discounted")
      q95 <- stats::quantile(x, 0.95, names = FALSE)
      # Rows still waiting for the later date are cut short by the
      # observation date, so they count as followed up to it. A row whose
      # event has happened, as a later event is recorded, or that may not
      # reach the event, is not waiting.
      pending <- of_k & is.na(delay) & is.finite(followed) &
        .edt_may_wait(
          date_mat[rows, , drop = FALSE], g[rows], paths[rows],
          st, e
        )
      if (any(pending)) {
        waited <- .edt_waiting_q95(
          x, followed[pending], q95, limit_of, min_rows
        )
        q95 <- waited$q95
        if (waited$few) few <- c(few, names[kk])
      }
      longest[kk] <- q95
    }
  }
  if (all(is.na(longest))) {
    cli_abort(c(
      "No delay is recorded, so {.arg max_delay} cannot be set from the
      data.",
      i = "Give {.arg max_delay}."
    ))
  }
  filled <- names[is.na(longest)]
  longest[is.na(longest)] <- max(longest, na.rm = TRUE)
  max_delay <- stats::setNames(limit_of(longest), names)
  .edt_max_delay_messages(
    max_delay, discounted, filled, few, n_values, min_rows
  )
  return(max_delay)
}

#' Warn that a later entry event can cut the default maximum delays short
#'
#' A line list defined by an entry event after the root holds only those
#' whose entry event has happened by the observation time. The delays up to
#' the entry event are then cut short without any row waiting for them, so
#' the default `max_delay` cannot allow for it.
#' @param entry The entry event, or `NULL`.
#' @param st The tree structure from [.edt_delay_structure()].
#' @param row_obs Observation time of each row.
#' @return `NULL`, invisibly, with a warning when the entry event ends a
#'   delay and an observation time is finite.
#' @keywords internal
.edt_check_entry_default <- function(entry, st, row_obs) {
  e <- match(entry, st$events)
  if (length(e) == 1L && !is.na(e) && any(st$parent[, e] > 0L) &&
    any(is.finite(row_obs))) {
    cli_warn(c(
      "The default {.arg max_delay} may be too short for the delays up to
      the entry event {.val {entry}}.",
      i = "The line list holds only those whose entry event has happened by
      {.arg obs_date}, so the longest of these delays are not yet in it.
      Give {.arg max_delay} for them."
    ))
  }
  return(invisible(NULL))
}

#' Whether each row may still be waiting for an event
#'
#' A row may be waiting for an unrecorded event only if every pathway it may
#' take reaches the event and no event after it is recorded.
#' @param date_mat Recorded dates of the rows, one column per event.
#' @param g,paths First possible pathway and bit mask of the possible
#'   pathways of each row.
#' @param st The tree structure from [.edt_delay_structure()].
#' @param e The event.
#' @return A logical vector, one per row.
#' @keywords internal
.edt_may_wait <- function(date_mat, g, paths, st, e) {
  n_g <- nrow(st$active)
  out <- rep(TRUE, length(g))
  for (h in seq_len(n_g)) {
    may_take <- bitwAnd(paths, 2L^(h - 1L)) > 0L
    if (st$active[h, e] == 0L) {
      out[may_take] <- FALSE
      next
    }
    # Events below `e` in pathway `h`.
    below <- vapply(seq_along(st$events), function(f) {
      return(f != e && e %in% .edt_path_up(st, h, f))
    }, logical(1))
    if (any(below)) {
      later <- rowSums(!is.na(date_mat[, below, drop = FALSE])) > 0L
      out[g == h & later] <- FALSE
    }
  }
  return(out)
}

#' Quantile of a delay from recorded and pending rows
#'
#' The Kaplan-Meier estimate of the distribution of a delay, with each
#' recorded delay an event and each row still waiting for its later date
#' censored at the days it has been followed.
#' @param x Recorded delays in days.
#' @param waiting Days followed by each row still waiting.
#' @param p The probability.
#' @return The smallest recorded delay at which the estimated distribution
#'   reaches `p`, or `NULL` if it does not.
#' @keywords internal
.edt_km_quantile <- function(x, waiting, p) {
  surv <- 1
  for (t in sort(unique(x))) {
    at_risk <- sum(x >= t) + sum(waiting >= t)
    surv <- surv * (1 - sum(x == t) / at_risk)
    if (1 - surv >= p) {
      return(t)
    }
  }
  return(NULL)
}

#' A fixed root curve from an incidence curve
#'
#' @param curve A data frame with columns `date` and `incidence`, such as
#'   the median incidence by date from `epinowcast` or `EpiNow2`.
#' @param date_min,obs_date First and last day of the root window, as
#'   integers.
#' @return The log of the curve over the window, normalised over it.
#' @keywords internal
.edt_fixed_curve <- function(curve, date_min, obs_date) {
  assert_names(names(curve), must.include = c("date", "incidence"))
  assert_numeric(curve$incidence, any.missing = FALSE)
  days <- date_min:obs_date
  at <- match(days, as.integer(as.Date(curve$date)))
  if (anyNA(at)) {
    cli_abort(c(
      "The root curve must cover every day from {.arg date_min} to the
      latest {.arg obs_date}.",
      x = "It has no value on {sum(is.na(at))} of them."
    ))
  }
  inc <- curve$incidence[at]
  if (any(inc <= 0)) {
    cli_abort("The root curve must be positive on every day.")
  }
  return(log(inc) - log(sum(inc)))
}

#' Observation time of each row of a line list
#' @param obs_date `NULL`, a date, `Inf`, or the name of a column of
#'   `data`.
#' @param data The line list.
#' @param date_mat Matrix of the last day of each recorded date, as
#'   integers.
#' @return A numeric vector with one observation time per row, as days
#'   since the epoch, `Inf` for no censoring. With `obs_date = NULL` every
#'   row gets the latest recorded date.
#' @keywords internal
.edt_obs_time <- function(obs_date, data, date_mat) {
  n <- nrow(data)
  if (is.null(obs_date)) {
    return(rep(max(date_mat, na.rm = TRUE), n))
  }
  if (is.character(obs_date) && length(obs_date) == 1 &&
    obs_date %in% names(data)) {
    out <- .edt_as_time(data[[obs_date]])
    if (anyNA(out)) {
      cli_abort("Column {.val {obs_date}} has missing dates.")
    }
    return(out)
  }
  assert_scalar(obs_date)
  return(rep(.edt_as_time(obs_date), n))
}

#' Time each row was followed
#'
#' A row is followed to its last contact date, or to its observation time
#' where it has none.
#'
#' @param last_contact `NULL` or the name of a column of `data` of last contact
#'   dates, `NA` for the row's observation time. A column that is not valid is
#'   left for [.edt_censor_time()] to report.
#' @param data The line list.
#' @param row_obs Observation time of each row, from [.edt_obs_time()].
#' @return A numeric vector of times, as days since the epoch.
#' @keywords internal
.edt_follow_time <- function(last_contact, data, row_obs) {
  if (!is.character(last_contact) || length(last_contact) != 1L ||
    !last_contact %in% names(data)) {
    return(row_obs)
  }
  cdate <- suppressWarnings(.edt_as_time(data[[last_contact]]))
  given <- !is.na(cdate) & is.finite(cdate)
  return(ifelse(given, pmin(cdate, row_obs), row_obs))
}

# The name of the argument for the last contact dates, for messages.
.edt_censor_arg <- "last_contact"

#' Censoring time of each row of a line list
#'
#' @param last_contact `NULL` or the name of a column of `data` of last contact
#'   dates, `NA` for the row's observation time.
#' @param data The line list.
#' @param date_mat Matrix of recorded dates as integers.
#' @param win The root window from [.edt_root_window()].
#' @param out The model columns from [.edt_model_columns()].
#' @param st The tree structure from [.edt_delay_structure()].
#' @param entry `NULL` or an event name.
#' @return An integer vector of censoring times in days from each row's
#'   anchor, the row's `edt_tobs` where there is no last contact date.
#' @keywords internal
.edt_censor_time <- function(last_contact, data, date_mat, win, out, st,
                             entry) {
  if (is.null(last_contact)) {
    return(out$edt_tobs)
  }
  arg <- .edt_censor_arg
  assert_string(last_contact)
  if (!last_contact %in% names(data)) {
    cli_abort("{.arg {arg}} must name a column of the data.")
  }
  cdate <- .edt_as_time(data[[last_contact]])
  if (any(is.infinite(cdate), na.rm = TRUE)) {
    cli_abort("Column {.val {last_contact}} must hold dates or {.code NA}.")
  }
  given <- !is.na(cdate)
  if (any(cdate[given] > win$row_obs[given])) {
    cli_abort(
      "Last contact dates must be on or before {.arg obs_date}."
    )
  }
  anchor <- as.numeric(out$.anchor)
  if (any(cdate[given] < anchor[given])) {
    cli_abort(
      "Last contact dates must be on or after a row's first recorded date."
    )
  }
  e <- match(entry, st$events)
  if (length(e) == 1L && !is.na(e) && e > 0L) {
    rec <- !is.na(date_mat[, e]) & given
    if (any(cdate[rec] < date_mat[rec, e])) {
      cli_abort(
        "Last contact dates must be on or after the recorded date of the entry
        event {.val {entry}}."
      )
    }
  }
  .edt_check_after_contact(cdate, date_mat, st, e)
  return(as.integer(ifelse(given, cdate - anchor, out$edt_tobs)))
}

#' Check that no event is recorded after the last contact date
#'
#' Last contact is the last day a person's events can be recorded, so every
#' recorded date is on or before it. The entry event is checked against it
#' by [.edt_censor_time()], and without an entry event the root of each
#' pathway is the event that puts a person in the line list, so it is not
#' checked here. A date known to a range counts by its first day, which is
#' what `date_mat` holds.
#'
#' @param cdate Last contact dates as days, `NA` for none.
#' @param date_mat Matrix of recorded dates as days, a column for each event.
#' @param st The tree structure from [.edt_delay_structure()].
#' @param e The column of the entry event, `NA` for none.
#' @return `NULL`, or an error that names each event recorded after the last
#'   contact date, the number of rows and an example.
#' @keywords internal
.edt_check_after_contact <- function(cdate, date_mat, st, e) {
  arg <- .edt_censor_arg
  exempt <- if (length(e) == 1L && !is.na(e) && e > 0L) {
    e
  } else {
    unique(st$order[, 1])
  }
  bad <- vapply(seq_along(st$events), function(j) {
    return(!j %in% exempt && any(date_mat[, j] > cdate, na.rm = TRUE))
  }, logical(1))
  if (!any(bad)) {
    return(invisible(NULL))
  }
  found <- vapply(which(bad), function(j) {
    rows <- which(date_mat[, j] > cdate)
    return(sprintf(
      "%s is after it in %d row%s, for example row %d (%s after %s).",
      encodeString(st$events[j], quote = "\""), length(rows),
      if (length(rows) == 1L) "" else "s", rows[1],
      format(as.Date(date_mat[rows[1], j])), format(as.Date(cdate[rows[1]]))
    ))
  }, character(1))
  return(cli_abort(c(
    "A recorded date is after the row's last contact date.",
    stats::setNames(found, rep("x", length(found))),
    i = "Last contact is the last day a person's events can be recorded.
    Set {.arg {arg}} on or after the date, or to {.code NA}."
  )))
}

#' Dates as days since the epoch, keeping `Inf`
#' @param x Dates, or `Inf`.
#' @return A numeric vector.
#' @keywords internal
.edt_as_time <- function(x) {
  if (is.numeric(x) && !inherits(x, "Date")) {
    out <- rep(NA_real_, length(x))
    out[is.infinite(x) & x > 0] <- Inf
    fin <- is.finite(x)
    out[fin] <- as.numeric(as.Date(x[fin]))
    return(out)
  }
  return(as.numeric(as.Date(x)))
}

# Rows with `obs_date = Inf` hold this in `edt_tobs`. It is far beyond any
# date, so no event counts as not yet happened.
.edt_inf_time <- 1000000000L

#' Whether an observation time is infinite
#' @param tobs Observation times, relative or absolute.
#' @return A logical vector.
#' @keywords internal
.edt_is_inf <- function(tobs) {
  return(tobs >= .edt_inf_time)
}

#' Check the entry event of a line list
#' @param entry `NULL` or an event name.
#' @param st The tree structure from [.edt_delay_structure()].
#' @return `NULL` when the line list is defined by the root event of every
#'   pathway, otherwise `entry`.
#' @keywords internal
.edt_check_entry <- function(entry, st) {
  if (is.null(entry)) {
    return(NULL)
  }
  assert_string(entry)
  e <- match(entry, st$events)
  if (is.na(e)) {
    cli_abort(
      "{.arg entry} must be one of the events: {.val {st$events}}."
    )
  }
  if (any(st$active[, e] == 0L)) {
    cli_abort(
      "{.arg entry} must be an event in every pathway."
    )
  }
  if (all(st$order[, 1] == e)) {
    return(NULL)
  }
  return(entry)
}

#' Index of the entry event
#' @param entry `NULL` or an event name, as returned by [.edt_check_entry()].
#' @param st The tree structure from [.edt_delay_structure()].
#' @return The entry event's index, or `0` when the line list is defined by
#'   the root event.
#' @keywords internal
.edt_entry_index <- function(entry, st) {
  if (is.null(entry)) {
    return(0L)
  }
  return(match(entry, st$events))
}

#' Columns the `epidisttree` model passes to Stan
#'
#' Their order is the order of the `vint` variables in the model.
#' The last days, the possible pathways and the unit of each row are kept
#' with the data but not passed to the likelihood.
#' @param st The tree structure from [.edt_delay_structure()].
#' @return Character vector of column names.
#' @keywords internal
.edt_vint_cols <- function(st) {
  n_e <- length(st$events)
  return(c(
    "edt_pathway", "edt_tobs", "edt_tcens", "edt_tref", "edt_win",
    "edt_ewin",
    paste0("edt_d", seq_len(n_e)), "edt_stratum", "edt_curve",
    paste0("edt_u", seq_len(n_e)), "edt_paths", "edt_unit"
  ))
}

#' Check an `epidist_tree_model` object
#'
#' Checks that the columns the likelihood reads, `y` and `n` are present,
#' that the columns the likelihood reads are whole numbers without missing
#' values, and that `n` is not negative.
#'
#' @inheritParams epidist::assert_epidist
#' @param ... Not used.
#' @returns `NULL`, invisibly, or an error.
#' @family epidisttree_model
#' @method assert_epidist epidist_tree_model
#' @importFrom epidist assert_epidist
#' @export
assert_epidist.epidist_tree_model <- function(data, ...) {
  assert_data_frame(data)
  cols <- .edt_vint_cols(attr(data, "structure"))
  assert_names(names(data), must.include = c(cols, "y", "n"))
  for (col in cols) {
    assert_integerish(data[[col]], any.missing = FALSE)
  }
  assert_numeric(data$n, lower = 0)
  return(invisible(NULL))
}

#' Check if an object is an `epidist_tree_model`
#' @param data An object.
#' @return A logical.
#' @family epidisttree_model
#' @export
#' @examples
#' delays <- epidisttree_delays("onset", "report")
#' ll <- data.frame(
#'   onset = as.Date(c("2025-01-01", "2025-01-03")),
#'   report = as.Date(c("2025-01-04", "2025-01-06"))
#' )
#' is_epidist_tree_model(as_epidist_tree_model(ll, delays, max_delay = 10))
#' is_epidist_tree_model(ll)
is_epidist_tree_model <- function(data) {
  return(inherits(data, "epidist_tree_model"))
}

#' The `epidisttree` model as an `epidist` model type
#'
#' `epidisttree` registers a model for line lists with several event dates per
#' individual as an [epidist::epidist()] model type. True event dates are
#' linked by delays on a tree. A recorded
#' date is wrong with probability `perror`, in which case its error family
#' sets where it falls (see [epidisttree_family()]). Dates may be missing.
#' Rather than sampling the true dates and error indicators, the likelihood
#' sums over them, in closed form
#' for trees of depth one or two and on a daily grid otherwise, so the model
#' can be fitted by `brms` with Hamiltonian Monte Carlo.
#'
#' The distributional parameters are, for each delay, its location and second
#' parameter (see [epidisttree_delays()]), `perror` and `pmiss` (logit
#' link), an offset to each for every event, `perror<event>` and
#' `pmiss<event>` (identity link, on the logit scale), the parameters of the
#' error family (`errorscale`, `errorsd` and the mixing weights
#' `errortheta<family>`, see [epidisttree_family()]), `pgrowth` (identity
#' link, with `primary = "expgrowth"`) and `lroot`, the log root curve (with
#' `primary = "curve"`). Each takes a `brms` formula, for example
#' `brms::bf(mu ~ 1, muhd ~ age, perror ~ site)`. The `perror` and `pmiss`
#' formulas apply to every event. An offset's formula adds terms for its
#' event alone, for example `brms::bf(mu ~ 1, pmiss ~ site, pmisshosp ~ age)`.
#' An offset is fixed at `0` unless the formula names it.
#'
#' Every delay is discretised to daily dates with the double censored
#' distributions of `primarycensored`, truncated at `max_delay`. Chaining
#' daily distributions through an unrecorded intermediate event ignores the
#' time within that day, which is an approximation.
#'
#' @name epidisttree-model
#' @family epidisttree_model
NULL

#' Create the model-specific component of the `epidisttree` custom family
#'
#' Sets each delay's family and the error family from [epidisttree_family()],
#' and builds the `brms` custom family with every distributional parameter of
#' the model (see [epidisttree-model]).
#'
#' @inheritParams epidist::epidist_family_model
#' @param ... Not used.
#' @returns A `brms` custom family object.
#' @family epidisttree_model
#' @method epidist_family_model epidist_tree_model
#' @importFrom epidist epidist_family_model
#' @export
epidist_family_model.epidist_tree_model <- function(data, family, ...) {
  delays <- attr(data, "delays")
  attr(data, "delays") <- .edt_set_families(
    delays, .edt_delay_families(family, delays)
  )
  error <- family$error %||% "uniform"
  attr(data, "error") <- .edt_check_error(error)
  attr(data, "error_reach") <- .edt_error_reach(error)
  spec <- .edt_dpar_spec(data)
  vint_cols <- .edt_vint_cols(attr(data, "structure"))
  n_vint <- length(vint_cols)
  curve_vint <- match("edt_curve", vint_cols)
  # The last days are one array of data, as the lpmf takes at most 65
  # arguments in R. The possible pathways are only kept with the data.
  upper_vint <- match(
    paste0("edt_u", seq_along(attr(data, "structure")$events)), vint_cols
  )
  paths_vint <- match("edt_paths", vint_cols)
  unit_vint <- match("edt_unit", vint_cols)
  fam <- brms::custom_family(
    "tree",
    dpars = spec$dpars, links = spec$links,
    lb = spec$lb, ub = spec$ub,
    type = "int",
    # The row data are sliced to the rows brms passes to the likelihood, so
    # the same call works with and without `reduce_sum` threading.
    vars = c(
      # The root curve of each row is read through the strata.
      paste0(
        "vint",
        setdiff(
          seq_len(n_vint),
          c(curve_vint, upper_vint, paths_vint, unit_vint)
        ),
        "[start:end]"
      ),
      "vreal1[start:end]",
      "edt_tree", "edt_depth",
      "edt_reach", "edt_strata", "edt_D", "edt_Dk",
      "edt_NF", "edt_entry_reach",
      "edt_pairs", "edt_pair",
      "edt_closed", "edt_lags", "edt_tails", "edt_lagid", "edt_tailid",
      "edt_cix", "edt_basis", "edt_crow", "edt_kb", "edt_cmp",
      "edt_uppers", "start",
      "primary_params",
      if (identical(attr(data, "primary"), "curve")) "edt_lq"
    ),
    loop = FALSE,
    log_lik = .edt_log_lik,
    posterior_predict = .edt_posterior_predict,
    posterior_epred = .edt_posterior_epred
  )
  fam$epidisttree <- c(.edt_info(data), list(spec = spec))
  # Shared by the rows of a `brms` call, see .edt_cache_of().
  fam$edt_cache <- new.env(parent = emptyenv())
  # Holds the reach of an error kernel once the model is built, for a refit,
  # see .edt_refit().
  fam$edt_store <- new.env(parent = emptyenv())
  # Dispatches `epidist::epidist_delay_family()`.
  class(fam) <- c("epidisttree_family", class(fam))
  return(fam)
}

#' Attributes of an `epidist_tree_model` kept with a fit
#' @return Character vector of attribute names.
#' @keywords internal
.edt_attrs <- function() {
  return(c(
    "delays", "structure", "obs_date", "date_min",
    "max_delay", "primary", "quad_nodes",
    "entry", "edt_W", "root_lq", "edt_fixed", "error", "error_reach"
  ))
}

#' The settings of a `epidisttree` model
#'
#' The settings are the attributes named in [.edt_attrs()]. Data keep them
#' as attributes. The family keeps them in `epidisttree`, as do a fit and a
#' `brmsprep` through their family.
#' @param x An `epidist_tree_model`, or anything
#'   [.edt_family_info()] takes.
#' @param fit `NULL`, or anything [.edt_family_info()] takes. Its delays,
#'   which carry the fitted families, replace those of `x`.
#' @return A named list.
#' @keywords internal
.edt_info <- function(x, fit = NULL) {
  info <- if (is.data.frame(x)) attributes(x) else .edt_family_info(x)
  info <- info[intersect(.edt_attrs(), names(info))]
  if (!is.null(fit)) {
    fam <- .edt_family_info(fit)
    info[c("delays", "error", "error_reach")] <- fam[
      c("delays", "error", "error_reach")
    ]
  }
  return(info)
}

#' What the `epidisttree` family keeps of a model
#'
#' @param x A `epidisttree` family, or an object with one as its `family`,
#'   such as a `brmsfit` or a `brmsprep`.
#' @return The settings in [.edt_attrs()] and `spec`, the output of
#'   [.edt_dpar_spec()].
#' @keywords internal
.edt_family_info <- function(x) {
  # A family's own `family` element is its name.
  fam <- if (is.list(x$family)) x$family else x
  info <- fam$epidisttree
  if (is.null(info)) {
    cli_abort(
      "Not from an {.cls epidist_tree_model}: no settings in the family."
    )
  }
  return(info)
}

#' Set attributes from a list
#'
#' @param x An object.
#' @param attrs A named list of attributes.
#' @param overwrite Whether to replace attributes `x` already has.
#' @return `x` with the attributes set.
#' @keywords internal
.edt_set_attrs <- function(x, attrs, overwrite = TRUE) {
  for (a in names(attrs)) {
    if (overwrite || is.null(attr(x, a))) attr(x, a) <- attrs[[a]]
  }
  return(x)
}

#' Attributes of a data frame other than its names, row names and class
#'
#' @param x A data frame.
#' @return A named list.
#' @keywords internal
.edt_extra_attrs <- function(x) {
  attrs <- attributes(x)
  return(attrs[setdiff(names(attrs), c("names", "row.names", "class"))])
}

#' Distributional parameters of a `epidisttree` model
#' @param data An `epidist_tree_model`.
#' @return A list with `dpars`, `links`, `lb`, `ub`, `delay` (the
#'   parameter names of each delay) and `offsets` (the per-event offsets of
#'   `perror` and `pmiss`, from [.edt_offset_dpars()]).
#' @keywords internal
.edt_dpar_spec <- function(data) {
  delays <- attr(data, "delays")
  delay_dpars <- .edt_delay_dpars(delays)
  links <- unlist(lapply(delays$family, function(f) {
    return(c(f$link, f$other_links))
  }))
  delay_lb <- unlist(lapply(delays$family, function(f) {
    return(c(NA_real_, as.numeric(lapply(f$other_bounds, `[[`, "lb"))))
  }))
  offsets <- .edt_offset_dpars(attr(data, "structure")$events)
  offset_dpars <- unlist(offsets, use.names = FALSE)
  ppath <- .edt_ppath_dpars(attr(data, "structure")$pathways)
  err <- .edt_error_dpars(.edt_error(data))
  dpars <- c(
    unlist(delay_dpars), "perror", err$dpars, "pmiss", offset_dpars, ppath
  )
  links <- c(
    links, "logit", err$links, "logit",
    rep("identity", length(offset_dpars) + length(ppath))
  )
  primary <- epidist::epidist_primary(.edt_primary_name(data))
  lb <- c(delay_lb, rep(NA_real_, length(dpars) - length(delay_lb)))
  ub <- rep(NA_real_, length(dpars))
  dpars <- c(dpars, primary$dpars)
  links <- c(links, primary$links)
  lb <- c(lb, as.numeric(lapply(primary$bounds, `[[`, "lb")))
  ub <- c(ub, as.numeric(lapply(primary$bounds, `[[`, "ub")))
  if (.edt_smooth_curve(data)) {
    dpars <- c(dpars, "lroot")
    links <- c(links, "identity")
    lb <- c(lb, NA_real_)
    ub <- c(ub, NA_real_)
  }
  prob <- dpars %in% c("perror", "pmiss")
  lb[prob] <- 0
  ub[prob] <- 1
  if (anyDuplicated(dpars)) {
    cli_abort(c(
      "Distributional parameter names must be unique.",
      x = "{.val {unique(dpars[duplicated(dpars)])}} {?is/are} repeated.",
      i = "Rename the events or delays."
    ))
  }
  lb[dpars %in% err$sizes] <- 0
  return(list(
    dpars = dpars, links = links, lb = lb, ub = ub, delay = delay_dpars,
    offsets = offsets, ppath = ppath, error = err
  ))
}

#' Pathway probability parameter names
#'
#' Each pathway but the first has a parameter, `ppath` followed by the lower
#' case letters of its name. It is the log-odds of that pathway against the
#' first, as in the softmax of `brms`'s `categorical` family.
#' @param pathways Pathway names, in the order of the delay structure.
#' @return The parameter names, empty with one pathway.
#' @keywords internal
.edt_ppath_dpars <- function(pathways) {
  if (length(pathways) < 2) {
    return(character(0))
  }
  key <- .edt_name_key(pathways)
  if (!all(nzchar(key)) || anyDuplicated(key)) {
    cli_abort(c(
      "Pathway names must give unique pathway probability parameter names.",
      i = paste(
        "They use only the lower case letters of each pathway name.",
        "Rename the pathways."
      )
    ))
  }
  return(paste0("ppath", key[-1]))
}

#' The error family of a `epidisttree` model
#' @param data An `epidist_tree_model`.
#' @return The error family, as in [epidisttree_family()]. Data without one
#'   have uniform errors.
#' @keywords internal
.edt_error <- function(data) {
  return(attr(data, "error") %||% "uniform")
}

#' Distributional parameters of an error family
#'
#' A Laplace kernel takes `errorscale` and a normal kernel `errorsd`, each
#' with a log link. A mixture takes a mixing weight for each family but the
#' first, which is the reference, as in [brms::mixture()]. The weights are
#' named by family, such as `errorthetalaplace`, as `brms` keeps names that
#' end in a number for its own mixtures.
#' @param error The error family, as in [epidisttree_family()].
#' @return A list of `dpars` and `links`, the `sizes` (the kernel
#'   parameters) and `size`, the kernel parameter of each family (`NA` for
#'   `"uniform"`), and `theta`, the mixing weight of each family (`NA` for
#'   the first).
#' @keywords internal
.edt_error_dpars <- function(error) {
  size <- unname(.edt_kernel_sizes(error)[error])
  theta <- c(NA_character_, sprintf("errortheta%s", error[-1]))
  sizes <- size[!is.na(size)]
  thetas <- theta[!is.na(theta)]
  return(list(
    dpars = c(sizes, thetas),
    links = c(rep("log", length(sizes)), rep("identity", length(thetas))),
    sizes = sizes, size = size, theta = theta
  ))
}

#' Mixing weights of an error mixture
#'
#' A softmax with the first family as reference, whose linear predictor is
#' 0, as in [brms::mixture()].
#' @param eta A draw by family matrix of the linear predictors of every
#'   family but the first, or a vector for one family.
#' @return A draw by family matrix of weights that sum to one, the first
#'   family first.
#' @keywords internal
.edt_softmax_theta <- function(eta) {
  return(exp(.edt_row_log_softmax(cbind(0, eta))))
}

#' Largest shift of an error kernel
#'
#' Where each kernel falls below 1% of its peak: `s log(100)` for a Laplace
#' kernel of scale `s` and `sd sqrt(2 log(100))` for a normal kernel,
#' rounded up, with the scale at a high quantile of its prior (see
#' [.edt_scale_bound()]). A mixture takes the largest. The reach is Stan
#' data, set from the prior the fit uses, so the Stan code does not depend
#' on it. Without one it uses the default priors. If the shift is longer than
#' the days from `date_min` to the observation time, it is cut to that
#' length, with a warning.
#' @param error The error family, as in [epidisttree_family()].
#' @param prior A `brmsprior` of the fit, or `NULL` for the default priors.
#' @param data,formula The transformed data and the formula, used to bound a
#'   scale that has predictors. `NULL` without a prior.
#' @return The reach in days, `0` without a kernel.
#' @keywords internal
.edt_error_reach <- function(error, prior = NULL, data = NULL,
                             formula = NULL) {
  reach <- 0L
  for (kernel in .edt_error_kernels()[setdiff(error, "uniform")]) {
    s <- exp(.edt_scale_bound(kernel$size, prior, data, formula))
    reach <- max(reach, as.integer(ceiling(s * kernel$reach)))
  }
  limit <- if (!is.null(data) && "edt_ewin" %in% names(data)) {
    max(data$edt_ewin) - 1L
  }
  if (!is.null(limit) && reach > limit) {
    cli::cli_warn(c(
      "The error kernel's prior extends {reach} days, longer than the
      window of wrong dates, so it is cut to {limit} days.",
      i = "Narrow the prior on the kernel's scale if wrong dates cannot
      fall that far from the true date."
    ))
    reach <- as.integer(limit)
  }
  return(reach)
}

#' High quantile of a kernel scale's prior, on the log scale
#'
#' The `.edt_reach_quantile()` quantile of the intercept prior of `dpar`.
#' With predictors, each fixed effect adds the same quantile of the size of
#' its coefficient times its largest centred value in `data`, as `brms`
#' centres the predictors of the intercept. A coefficient with a flat prior,
#' or a term that is not a fixed effect, cannot be bounded this way, so it
#' is left out with a warning, as is a non-linear formula. A scale the
#' formula fixes, such as `errorscale = 10`, is that value.
#' @param dpar `errorscale` or `errorsd`.
#' @inheritParams .edt_error_reach
#' @return The bound on the log scale.
#' @keywords internal
.edt_scale_bound <- function(dpar, prior = NULL, data = NULL, formula = NULL) {
  # A scale the formula fixes is known.
  fixed_at <- if (!is.null(formula)) formula$pfix[[dpar]]
  if (!is.null(fixed_at)) {
    return(log(fixed_at))
  }
  p_hi <- .edt_reach_quantile()
  default <- .edt_prior_quantile(.edt_priors()[[dpar]], p_hi)
  if (is.null(prior)) {
    return(default)
  }
  rows <- prior[prior$dpar == dpar, , drop = FALSE]
  int <- rows$prior[rows$class == "Intercept" & !nzchar(rows$coef)]
  bound <- if (length(int) == 1L && nzchar(int)) {
    .edt_prior_quantile(int, p_hi)
  } else {
    default
  }
  rhs <- if (!is.null(formula)) formula$pforms[[dpar]]
  if (is.null(rhs)) {
    return(bound)
  }
  if (isTRUE(attr(rhs, "nl"))) {
    cli::cli_warn(c(
      "The non-linear formula of {.code {dpar}} does not bound how far the
      error kernel extends.",
      i = "It can lengthen the kernel past the bound of a scale without
      predictors."
    ))
    return(bound)
  }
  parts <- .edt_formula_parts(rhs)
  fixed <- attr(stats::terms(parts$fe), "term.labels")
  if (any(c("sm", "re", "sp", "gp") %in% names(parts))) {
    cli::cli_warn(c(
      "Only the fixed effects of {.code {dpar}} bound how far the error
      kernel extends.",
      i = "Its other terms can lengthen the kernel past that."
    ))
  }
  if (length(fixed) == 0L) {
    return(bound)
  }
  x <- stats::model.matrix(
    stats::reformulate(fixed), as.data.frame(data[data$n > 0, , drop = FALSE])
  )[, -1L, drop = FALSE]
  spread <- apply(abs(sweep(x, 2, colMeans(x))), 2, max)
  for (coef in colnames(x)) {
    pr <- rows$prior[rows$class == "b" & rows$coef == coef]
    if (length(pr) == 0L || !nzchar(pr)) {
      pr <- rows$prior[rows$class == "b" & !nzchar(rows$coef)]
    }
    if (length(pr) == 0L || !nzchar(pr)) {
      cli::cli_warn(c(
        "The coefficient {.val {coef}} of {.code {dpar}} has a flat prior,
        so it cannot bound how far the error kernel extends.",
        i = "Give it a proper prior, such as
        {.code prior(normal(0, 1), class = \"b\", dpar = \"{dpar}\")}."
      ))
      next
    }
    size <- max(abs(.edt_prior_quantile(pr, c(1 - p_hi, p_hi))))
    bound <- bound + size * spread[[coef]]
  }
  return(bound)
}

#' The terms of one parameter's formula by type
#' @param f The formula of a parameter, such as `lroot ~ s(root_day)`.
#' @return The formula as [brms::brmsterms()] splits it. `fe` holds the fixed
#'   effects. `sm`, `re`, `sp` and `gp` are there only with smooths, group
#'   effects, special effects such as `mo()`, and Gaussian processes.
#' @keywords internal
.edt_formula_parts <- function(f) {
  # brms does not know the names of this family's parameters.
  f[[2]] <- quote(sigma)
  return(brms::brmsterms(brms::bf(y ~ 1, f))$dpars$sigma)
}

#' Quantile of the scale prior that sets the error kernel's reach
#' @return The quantile.
#' @keywords internal
.edt_reach_quantile <- function() {
  return(0.9)
}

#' Quantiles of a normal or Student t prior
#' @param prior A prior string, such as `"normal(log(3), 0.5)"`.
#' @param p Probabilities.
#' @return The quantiles. Other priors give an error.
#' @keywords internal
.edt_prior_quantile <- function(prior, p) {
  expr <- str2lang(prior)
  pars <- lapply(as.list(expr)[-1], eval, envir = baseenv())
  shape <- as.character(expr[[1]])
  if (shape == "constant") {
    return(rep(pars[[1]], length(p)))
  }
  if (shape == "normal") {
    return(stats::qnorm(p, pars[[1]], pars[[2]]))
  }
  if (shape == "student_t") {
    return(pars[[2]] + pars[[3]] * stats::qt(p, pars[[1]]))
  }
  return(cli::cli_abort(c(
    "How far the error kernel extends is set from a normal, Student t or
    constant prior on its scale, not {.code {prior}}.",
    i = "Use {.code normal()}, {.code student_t()} or {.code constant()} for
    the scale's intercept and coefficients."
  )))
}

#' Stop when a kernel-only error family cannot explain some individuals
#'
#' A Laplace or normal kernel gives no probability to a wrong date beyond
#' its reach (see [.edt_error_reach()]). Without a uniform component, an
#' individual whose recorded dates need such a wrong date has a likelihood
#' of zero for every parameter value, so sampling cannot start. A root that
#' would fall outside the root window needs one too. This stops before
#' fitting, naming how many individuals, their first recorded dates and the
#' remedies.
#' @param data An `epidist_tree_model` after
#'   [epidist::epidist_transform_data()].
#' @param reach The kernel's reach in days, from the prior the fit uses.
#' @return `NULL`, invisibly. It errors when some individuals cannot be
#'   explained.
#' @keywords internal
.edt_check_kernel_reach <- function(data, reach) {
  error <- .edt_error(data)
  sizes <- .edt_kernel_sizes(error)
  if ("uniform" %in% error || length(sizes) == 0L) {
    return(invisible(NULL))
  }
  bad <- .edt_unreachable(data, reach) & data$n > 0
  if (!any(bad)) {
    return(invisible(NULL))
  }
  n_bad <- sum(data$n[bad])
  from <- attr(data, "date_min")
  firsts <- format(sort(unique(from - data$edt_tref[bad])))
  ends <- format(range(from + data$edt_win[bad] - 1L))
  scale_dpar <- sizes[[1]]
  return(cli::cli_abort(c(
    "{n_bad} individual{?s} cannot be explained by the error kernel alone:
    a recorded date would have to be wrong by more than the {reach} days
    that it extends.",
    x = "First recorded: {.val {firsts}}. End of the root window:
    {.val {unique(ends)}}.",
    i = "That distance is set from the prior on the kernel's scale. Widen it
    with a prior on {.code {scale_dpar}}, such as
    {.code prior(normal(log(10), 0.5), class = \"Intercept\",
    dpar = \"{scale_dpar}\")}, or",
    " " = "let wrong dates fall anywhere with a mixture with uniform
    errors, such as
    {.code epidisttree_family(error = c(\"uniform\", \"{names(sizes)[1]}\"))}."
  )))
}

#' Rows no true dates can explain with every error within a reach
#'
#' Every delay's pmf is positive from `0` to its maximum delay less one, so
#' a row has positive likelihood under a kernel-only error family exactly
#' when some true dates give every delay in that range and put every
#' recorded date within `reach` of its true date, with the root in the row's
#' root window (see [.edt_dates_fit()]). The observation time of the other
#' events is not used, so a row this flags cannot be explained, while a row
#' it passes may still fail on it.
#' @inheritParams .edt_check_kernel_reach
#' @return A logical vector over the rows of `data`, `TRUE` where no true
#'   dates can explain the row.
#' @keywords internal
.edt_unreachable <- function(data, reach) {
  st <- attr(data, "structure")
  dates <- .edt_model_dates(data)
  recorded <- dates != .edt_missing_date
  paths <- data[["edt_paths"]]
  if (is.null(paths)) {
    paths <- bitwShiftL(1L, data$edt_pathway - 1L)
  }
  # A recorded date for an event a pathway does not have rules it out.
  for (g in seq_len(nrow(st$active))) {
    lacks <- rowSums(recorded[, st$active[g, ] == 0L, drop = FALSE]) > 0L
    paths[lacks] <- bitwAnd(paths[lacks], bitwNot(bitwShiftL(1L, g - 1L)))
  }
  return(!.edt_dates_fit(
    ifelse(recorded, dates - reach, -Inf),
    ifelse(recorded, dates + reach, Inf),
    paths, st, attr(data, "max_delay"),
    root_lo = data$edt_tref, root_hi = data$edt_tref + data$edt_win - 1L
  ))
}

#' Reach of a model's error kernels
#' @param data An `epidist_tree_model`.
#' @return The `error_reach` attribute, or the reach of its error family.
#' @keywords internal
.edt_error_reach_of <- function(data) {
  return(attr(data, "error_reach") %||% .edt_error_reach(.edt_error(data)))
}

#' Set the reach of the error kernels from the prior of the fit
#'
#' [epidist::epidist()] passes the prior the fit will use, so the reach,
#' which sizes Stan arrays, follows it. The family's store keeps it for a
#' refit.
#' @param data An `epidist_tree_model` after
#'   [epidist::epidist_transform_data()].
#' @param family The model's family.
#' @param formula The model formula.
#' @param prior A `brmsprior`, or `NULL` to keep the reach `data` has.
#' @return `data` with the attribute `error_reach`. It errors when some
#'   individuals cannot be explained within it.
#' @keywords internal
.edt_set_reach <- function(data, family, formula, prior = NULL) {
  if (!is.null(prior)) {
    attr(data, "error_reach") <- .edt_error_reach(
      .edt_error(data), prior, data, formula
    )
  }
  .edt_check_kernel_reach(data, .edt_error_reach_of(data))
  if (is.environment(family$edt_store)) {
    family$edt_store$error_reach <- .edt_error_reach_of(data)
  }
  return(data)
}

#' Indices that are missing as zero
#' @param x An integer vector with `NA` for none.
#' @return `x` with `NA` replaced by `0`.
#' @keywords internal
.edt_or_zero <- function(x) {
  x[is.na(x)] <- 0L
  return(x)
}

#' Whether a `epidisttree` model has a smooth root curve
#' @param data An `epidist_tree_model`.
#' @return `TRUE` with `primary = "curve"`, and `FALSE` otherwise or for a
#'   fixed root curve.
#' @keywords internal
.edt_smooth_curve <- function(data) {
  return(
    identical(attr(data, "primary"), "curve") &&
      is.null(attr(data, "root_lq"))
  )
}

#' Per-event offset parameter names
#'
#' Each event has an offset to `perror` and to `pmiss` on the logit scale.
#' @param events Event names.
#' @return A list with `perror` and `pmiss`, each the parameter name
#'   followed by the lower case letters of each event name, in event order.
#' @keywords internal
.edt_offset_dpars <- function(events) {
  key <- .edt_name_key(events)
  if (!all(nzchar(key)) || anyDuplicated(key)) {
    cli_abort(c(
      "Event names must give unique offset parameter names.",
      i = paste(
        "They use only the lower case letters of each event name.",
        "Rename the events."
      )
    ))
  }
  return(list(perror = paste0("perror", key), pmiss = paste0("pmiss", key)))
}

#' Parameters fixed unless the formula names them
#'
#' The one list of distributional parameters that are fixed at a value
#' unless the model formula frees them. [.edt_fix_dpars()] applies it when
#' the formula is built. Each per-event offset of `perror` and `pmiss` is
#' fixed at `0`, and freed by a formula of its own. When every row has
#' `obs_date = Inf`, `pmiss` is fixed at `0.5` too (see
#' [.edt_uncensored()]), and freed by a formula for it or for any of its
#' offsets. Add a parameter here to make it optional in the same way.
#' @param data An `epidist_tree_model`.
#' @return A named list, one element per parameter, each a list with
#'   `value`, the value it is fixed at, and `freed_by`, the parameters whose
#'   formulas free it.
#' @keywords internal
.edt_fixed_dpars <- function(data) {
  offsets <- unlist(
    .edt_offset_dpars(attr(data, "structure")$events),
    use.names = FALSE
  )
  out <- lapply(offsets, function(dp) {
    return(list(value = 0, freed_by = dp))
  })
  names(out) <- offsets
  # The pathway probabilities only enter the model when some row has more
  # than one possible pathway, or a formula names one of them. Naming one
  # frees them all, so they stay a softmax over every pathway.
  ppath <- .edt_ppath_dpars(attr(data, "structure")$pathways)
  if (!isTRUE(attr(data, "edt_open"))) {
    for (dp in ppath) {
      out[[dp]] <- list(value = 0, freed_by = ppath)
    }
  }
  # With nothing censored pmiss does not depend on the true dates, so it is
  # fixed unless something needs it. Naming an offset frees it, so the
  # offset has a rate to shift. The pathway probabilities need it too when
  # pathways differ in length: an open row's pathways leave different
  # numbers of events unrecorded, and every row is normalised by each
  # pathway's chance of a recorded date. So it is free whenever they are.
  if (.edt_uncensored(data) && !isTRUE(attr(data, "edt_open"))) {
    pmiss_offsets <- .edt_offset_dpars(attr(data, "structure")$events)$pmiss
    out$pmiss <- list(
      value = 0.5, freed_by = c("pmiss", pmiss_offsets, ppath)
    )
  }
  return(out)
}

#' Whether no row of a line list is censored
#'
#' A row is censored unless its observation time is `Inf`, set by
#' `obs_date = Inf`. With no row censored `pmiss` only adds a constant to
#' the log likelihood,
#' so the value it is fixed at does not matter. The model vignette's
#' missingness section shows why.
#' @param data An `epidist_tree_model`.
#' @return `TRUE` when every row has `obs_date = Inf` and no last contact date.
#' @keywords internal
.edt_uncensored <- function(data) {
  return(all(.edt_is_inf(data$edt_tobs) & .edt_is_inf(data$edt_tcens)))
}

#' Fix parameters unless the formula frees them
#'
#' A parameter in `fixed` is fixed at its value unless the formula gives it
#' a formula or a value of its own, or a parameter that frees it has a
#' formula or is fixed at a value other than its default.
#' @param formula The model formula.
#' @param fixed A list as returned by [.edt_fixed_dpars()].
#' @return The formula, with each parameter it does not free in `pfix`. Its
#'   `edt_defaults` attribute names the parameters fixed here, which
#'   [summary.epidist_fit()] does not print.
#' @keywords internal
.edt_fix_dpars <- function(formula, fixed) {
  frees <- function(dpar) {
    value <- formula$pfix[[dpar]]
    default <- fixed[[dpar]]$value
    return(
      !is.null(formula$pforms[[dpar]]) ||
        (!is.null(value) && !isTRUE(value == default))
    )
  }
  added <- character(0)
  for (dpar in names(fixed)) {
    given <- !is.null(formula$pforms[[dpar]]) ||
      !is.null(formula$pfix[[dpar]])
    if (!given && !any(vapply(fixed[[dpar]]$freed_by, frees, logical(1)))) {
      formula$pfix[[dpar]] <- fixed[[dpar]]$value
      added <- c(added, dpar)
    }
  }
  attr(formula, "edt_defaults") <- added
  return(formula)
}

#' Whether a fixed parameter value is zero
#'
#' The one test of whether an offset is fixed at zero, used by the Stan
#' code and by post-processing, so both skip the same offsets.
#' @param x A fixed value, or `NULL` for a parameter that is not fixed.
#' @return `TRUE` or `FALSE`.
#' @keywords internal
.edt_is_zero <- function(x) {
  return(is.numeric(x) && length(x) > 0 && all(x == 0))
}

#' Parameters a `epidisttree` model fixes
#'
#' @param data An `epidist_tree_model`. Its `edt_fixed` attribute,
#'   set by [epidist::epidist_transform_data()] from the formula, holds the
#'   parameters fixed and their values. Without it, the defaults of
#'   [.edt_fixed_dpars()] are used, as for a formula that frees none.
#' @return A named list of fixed values.
#' @keywords internal
.edt_fixed <- function(data) {
  fixed <- attr(data, "edt_fixed")
  if (is.null(fixed)) {
    fixed <- lapply(.edt_fixed_dpars(data), `[[`, "value")
  }
  return(fixed)
}

#' Define the model-specific component of the `epidisttree` custom formula
#'
#' Adds the variables the likelihood reads from the data, and fixes the
#' distributional parameters the formula leaves out, such as offsets it does
#' not name.
#'
#' @inheritParams epidist::epidist_formula_model
#' @param ... Not used.
#' @returns A `brmsformula` object.
#' @family epidisttree_model
#' @method epidist_formula_model epidist_tree_model
#' @importFrom epidist epidist_formula_model
#' @export
epidist_formula_model.epidist_tree_model <- function(data, formula,
                                                     ...) {
  .edt_check_main_formula(formula, attr(data, "delays"))
  vint <- toString(.edt_vint_cols(attr(data, "structure")))
  lhs <- stats::as.formula(
    paste0("y | vreal(n) + vint(", vint, ") ~ .")
  )
  formula <- stats::update(formula, lhs)
  formula <- .edt_fix_dpars(formula, .edt_fixed_dpars(data))
  if (.edt_smooth_curve(data)) {
    if (is.null(formula$pforms$lroot)) {
      formula <- formula + brms::lf(.edt_default_lroot())
    }
    formula$pforms$lroot <- .edt_inline_curve_vars(formula$pforms$lroot)
  }
  return(formula)
}

#' Check that the main formula is not another delay's parameter
#'
#' The left-hand side of the main formula is the first delay's `mu`.
#' A formula such as `bf(muhosp ~ x)` would put `x` on that `mu` and leave
#' `muhosp` as `~ 1`, so it is an error. A parameter of a later delay is a
#' family parameter followed by the delay's name. The parameter of another delay
#' takes its own formula, added with [brms::lf()].
#' @param formula The model's formula.
#' @param delays The `epidisttree_delays` object of the data.
#' @return `NULL`, invisibly. It aborts when the left-hand side names a
#'   parameter of a delay after the first.
#' @keywords internal
.edt_check_main_formula <- function(formula, delays) {
  lhs <- formula$formula[[2]]
  if (!is.symbol(lhs)) {
    return(invisible(NULL))
  }
  resp <- as.character(lhs)
  later <- delays$name[-1]
  # The family's parameters when the delays have one, and those of the
  # families epidist supports otherwise.
  base <- if (is.null(delays$family)) {
    c("mu", "sigma", "shape", "phi", "nu")
  } else {
    unique(unlist(lapply(delays$family, `[[`, "dpars")))
  }
  named <- later[vapply(
    later, function(k) resp %in% paste0(base, k), logical(1)
  )]
  if (length(named) > 0) {
    cli_abort(c(
      "The main formula names {.code {resp}}, a parameter of the
      {.val {named[1]}} delay.",
      x = "A formula such as {.code bf({resp} ~ x)} puts {.code x} on the
      first delay's {.code mu}, not on {.code {resp}}.",
      i = "Use {.code bf(mu ~ 1) + lf({resp} ~ x)} instead."
    ))
  }
  return(invisible(NULL))
}

#' Put the values of variables into the formula of a smooth root curve
#'
#' The curve's basis is built away from the user's environment, so a
#' variable such as `k` in `s(root_day, k = k)` would not be found there.
#' Numeric variables found in the formula's environment are replaced by
#' their values.
#' @param f The `lroot` formula.
#' @return The formula with those variables replaced.
#' @keywords internal
.edt_inline_curve_vars <- function(f) {
  env <- environment(f)
  vars <- setdiff(all.vars(f), c("lroot", "root_day"))
  vals <- Filter(
    is.numeric,
    mget(vars, envir = env, inherits = TRUE, ifnotfound = list(NULL))
  )
  if (length(vals) == 0) {
    return(f)
  }
  out <- do.call(substitute, list(f, vals))
  return(stats::as.formula(out, env = env))
}

#' Transform data for the `epidisttree` model
#'
#' Records the delay and error families on the data, and groups rows that
#' share a likelihood so each is evaluated once, with a weight `n`.
#'
#' @inheritParams epidist::epidist_transform_data_model
#' @param ... Not used.
#' @returns An `epidist_tree_model` object, ready for `brms`.
#' @family epidisttree_model
#' @method epidist_transform_data_model epidist_tree_model
#' @importFrom epidist epidist_transform_data_model
#' @export
epidist_transform_data_model.epidist_tree_model <- function(data,
                                                            family,
                                                            formula,
                                                            ...) {
  parts <- .edt_model_covariates(data, family, formula)
  data <- parts$data
  covs <- parts$covs
  derived <- parts$derived
  vint <- .edt_vint_cols(attr(data, "structure"))
  .edt_warn_unknown_missingness(data, formula, derived)
  # Rows with different possible pathways stay apart.
  by_cols <- unique(c(
    "y", setdiff(vint, c("edt_stratum", "edt_curve", "edt_unit")), "edt_paths",
    covs
  ))
  agg <- .edt_aggregate(data, by_cols)
  agg <- .edt_pathway_rows(
    agg, derived, length(attr(data, "structure")$pathways)
  )
  # The day of the root window does not split rows into strata, as the
  # curve covers every day of it.
  # With rows per pathway, an individual's rows stay in one block, so a
  # slice of `reduce_sum` never splits them (see .edt_block_layout()).
  blocks <- if (length(derived) > 0) .edt_unit_blocks(agg)
  strata <- .edt_order_strata(
    agg, data, formula, setdiff(covs, "root_day"), blocks$block
  )
  agg <- strata$rows
  agg$edt_curve <- 1L
  if (.edt_smooth_curve(data)) {
    agg$edt_curve <- .edt_curve_groups(agg, .edt_curve_vars(formula, agg))
    agg <- rbind(agg, .edt_window_rows(agg, attr(data, "edt_W")))
  }
  srow <- strata$srow
  if (!is.null(blocks)) {
    laid <- .edt_block_layout(agg, strata$block, blocks$nb)
    agg <- laid$rows
    srow <- match(seq_along(srow), agg$edt_stratum)
    attr(agg, "edt_blocks") <- c(nb = blocks$nb, size = laid$size)
  }
  attr(agg, "edt_srow") <- srow
  attr(agg, "edt_spmf") <- strata$spmf
  agg <- .edt_set_attrs(agg, .edt_extra_attrs(data))
  class(agg) <- class(data)
  n_agg <- sum(agg$n > 0)
  if (n_agg < nrow(data)) {
    cli_inform(
      "Aggregated {nrow(data)} individuals to {n_agg} unique patterns."
    )
  }
  return(agg)
}

#' The recorded dates of a model as a matrix
#'
#' The `edt_d` columns of an `epidist_tree_model`, relative to each
#' row's anchor. A subset of the columns is not a valid model, and
#' `epidist`'s methods for `epidist_data` warn and drop the class, so the
#' columns are taken from a plain data frame.
#' @param data An `epidist_tree_model`.
#' @param prefix `"edt_d"` for the first day of each date, `"edt_u"` for the
#'   last.
#' @return An integer matrix with one row per row of `data` and one column
#'   per event, `.edt_missing_date` where unrecorded.
#' @keywords internal
.edt_model_dates <- function(data, prefix = "edt_d") {
  st <- attr(data, "structure")
  cols <- paste0(prefix, seq_along(st$events))
  return(as.matrix(as.data.frame(data)[cols]))
}

#' Covariates derived from the pathway
#'
#' A covariate is derived from the pathway when it is the pathway column,
#' or when it is constant within each pathway among rows with one possible
#' pathway where it is recorded, and differs between pathways. A row with
#' one possible pathway whose value is unknown is then taken to have its
#' pathway's value (see [.edt_fill_pathway_covariates()]).
#' @param data An `epidist_tree_model`.
#' @param vars Covariate names to check.
#' @param pathways The pathway names.
#' @param known Whether each row's covariates are those of its `edt_pathway`.
#' @return The derived covariates, with attribute `values`, a list with
#'   each derived covariate's value for each pathway, named by pathway.
#' @keywords internal
.edt_pathway_covariates <- function(
  data, vars, pathways = attr(data, "structure")$pathways,
  known = bitwAnd(data$edt_paths, data$edt_paths - 1L) == 0L
) {
  values <- list()
  for (v in intersect(vars, names(data))) {
    if (identical(v, attr(data, "edt_pathway_col"))) {
      values[[v]] <- stats::setNames(pathways, pathways)
      next
    }
    x <- data[[v]][known]
    if (is.factor(x)) x <- as.character(x)
    g <- data$edt_pathway[known]
    seen <- !is.na(x)
    x <- x[seen]
    g <- g[seen]
    each <- lapply(seq_along(pathways), function(k) {
      return(unique(x[g == k]))
    })
    each <- .edt_value_from_name(each, pathways)
    if (!all(lengths(each) == 1L) || length(unique(unlist(each))) < 2L) {
      next
    }
    values[[v]] <- stats::setNames(unlist(each), pathways)
  }
  out <- as.character(names(values))
  attr(out, "values") <- values
  return(out)
}

#' Stop when a formula covariate is missing
#'
#' `brms` drops rows with a missing covariate without a message. A fit
#' that leaves out rows leaves out the people the model is meant to
#' describe, and biases it.
#' @param data An `epidist_tree_model`, after
#'   [.edt_fill_pathway_covariates()].
#' @param covs The formula covariates that are columns of `data`.
#' @return `NULL`, invisibly, or an error naming each covariate and the
#'   number of rows it is missing for.
#' @keywords internal
.edt_check_covariates <- function(data, covs) {
  n_na <- vapply(covs, function(v) {
    return(sum(is.na(data[[v]])))
  }, integer(1))
  n_na <- n_na[n_na > 0L]
  if (length(n_na) == 0L) {
    return(invisible(NULL))
  }
  items <- stats::setNames(
    paste0(
      "{.field ", names(n_na), "} is missing for ", n_na, " individual",
      ifelse(n_na == 1L, "", "s"), "."
    ),
    rep("x", length(n_na))
  )
  advice <- c(
    "{.pkg brms} drops rows with a missing covariate without a message,
    which would leave these individuals out of the fit.",
    "Give the covariate a value for every row, or use {.var pathway}.",
    "A covariate that follows the pathway is derived only if every pathway
    has a row with a known value."
  )
  cli_abort(c(
    "A formula covariate is missing for some individuals.",
    items,
    stats::setNames(advice, rep("i", length(advice)))
  ))
  return(invisible(NULL))
}

#' Values of a pathway covariate for pathways with no known row
#'
#' A pathway with no known row has no recorded value of a covariate, as
#' community survivors have no outcome report to close them. Where each
#' pathway that has values has one, and each is the same word of its name,
#' the name settles the rest. So `outcome` is the last word of
#' `hospitalised-alive`, and of `community-alive` too. At least two pathways
#' must have values, and one word position must hold for all of them.
#' @param each A list with the recorded values of each pathway.
#' @param pathways The pathway names.
#' @return `each`, with the pathways that had no value given one where the
#'   name settles it.
#' @keywords internal
.edt_value_from_name <- function(each, pathways) {
  none <- lengths(each) == 0L
  have <- which(lengths(each) == 1L)
  if (!any(none) || any(lengths(each) > 1L) || length(have) < 2L) {
    return(each)
  }
  words <- strsplit(pathways, "[^[:alnum:]]+")
  n_words <- max(lengths(words))
  # A position counts from the start of the name, or from its end.
  at <- function(k, j, from_end) {
    w <- words[[k]]
    j <- if (from_end) length(w) - j + 1L else j
    return(if (j >= 1L && j <= length(w)) w[j] else NA_character_)
  }
  for (from_end in c(FALSE, TRUE)) {
    holds <- vapply(seq_len(n_words), function(j) {
      return(all(vapply(have, function(k) {
        return(identical(at(k, j, from_end), each[[k]]))
      }, logical(1))))
    }, logical(1))
    if (sum(holds) == 1L) {
      j <- which(holds)
      each[none] <- lapply(which(none), function(k) {
        value <- at(k, j, from_end)
        return(if (is.na(value)) character(0) else value)
      })
      return(each)
    }
  }
  return(each)
}

#' Model data with the settings of a fit, and its covariates
#'
#' The delay families are resolved with the family, and the prior and Stan
#' code read them from the data, so they are copied to it. The Stan code takes
#' a fixed parameter as one value, so the data also hold those.
#' @param data An `epidist_tree_model`.
#' @param family The model's family.
#' @param formula The model formula.
#' @return A list with the `data`, the covariates `covs` the formula uses,
#'   checked and filled in where the pathway gives them, and those `derived`
#'   from the pathway, from [.edt_used_pathway_covariates()].
#' @keywords internal
.edt_model_covariates <- function(data, family, formula) {
  data <- .edt_set_attrs(data, .edt_info(data, family))
  attr(data, "edt_fixed") <- as.list(formula$pfix)
  vars <- setdiff(
    all.vars(brms::brmsterms(formula)$allvars),
    c("y", "n", .edt_vint_cols(attr(data, "structure")))
  )
  covs <- intersect(vars, names(data))
  data <- .edt_fill_pathway_covariates(data, covs)
  .edt_check_covariates(data, covs)
  return(list(
    data = data, covs = covs,
    derived = .edt_used_pathway_covariates(data, formula)
  ))
}

#' Covariates derived from the pathway that the parameters use
#'
#' Only parameters other than the pathway probabilities count, as the
#' pathway probabilities are those of a row before its pathway is known.
#' Without a pathway probability to estimate, each individual has one row
#' and its covariates are those of that row, so none is derived.
#' @inheritParams .edt_pathway_covariates
#' @param formula The model formula, with the parameters the model fixes.
#' @param ... `pathways` and `known`, passed to [.edt_pathway_covariates()].
#' @return As [.edt_pathway_covariates()], or an empty vector when no
#'   parameter mixes over pathways.
#' @keywords internal
.edt_used_pathway_covariates <- function(
  data, formula, pathways = attr(data, "structure")$pathways, ...
) {
  bt <- brms::brmsterms(formula)
  parts <- c(bt$dpars, bt$nlpars)
  parts <- parts[!startsWith(names(parts), "ppath")]
  used <- unique(unlist(lapply(parts, function(x) {
    return(if (is.null(x$allvars)) character(0) else all.vars(x$allvars))
  })))
  if (length(used) == 0) {
    return(character(0))
  }
  # Every pathway but the first has a probability parameter. They are
  # counted, as `pathways` may be numbers.
  n_fixed <- sum(startsWith(as.character(names(formula$pfix)), "ppath"))
  if (n_fixed >= length(pathways) - 1L) {
    return(character(0))
  }
  return(.edt_pathway_covariates(data, used, pathways, ...))
}

#' Warn about missingness that depends on a covariate open rows do not know
#'
#' A missingness parameter (`pmiss`, `pmiss<event>`) that uses a covariate
#' derived from the pathway has a different value for each possible pathway
#' of an open row. The row's likelihood then mixes these over its pathways,
#' so the data inform only their weighted average, not each value.
#' @param data An `epidist_tree_model`.
#' @param formula The model formula.
#' @param derived Output of [.edt_used_pathway_covariates()].
#' @return `NULL`, invisibly, after any warning.
#' @keywords internal
.edt_warn_unknown_missingness <- function(data, formula, derived) {
  if (length(derived) == 0) {
    return(invisible(NULL))
  }
  bt <- brms::brmsterms(formula)
  parts <- c(bt$dpars, bt$nlpars)
  parts <- parts[startsWith(names(parts), "pmiss")]
  values <- attr(derived, "values")
  paths <- data$edt_paths
  open_rows <- which(bitwAnd(paths, paths - 1L) > 0L)
  for (nm in names(parts)) {
    used <- intersect(all.vars(parts[[nm]]$allvars), derived)
    for (v in used) {
      varies <- vapply(open_rows, function(i) {
        set <- which(bitwAnd(paths[i], 2L^(seq_along(values[[v]]) - 1)) > 0L)
        return(length(unique(values[[v]][set])) > 1L)
      }, logical(1))
      if (any(varies)) {
        cli_warn(c(
          paste0(
            "{.field {nm}} uses {.field {v}}, which is not known for ",
            "{sum(varies)} open row{?s}."
          ),
          i = paste0(
            "Those rows mix the values of {.field {v}} over their possible ",
            "pathways, so the data inform only the average of the ",
            "missingness over them."
          )
        ))
      }
    }
  }
  return(invisible(NULL))
}

#' Fill in the pathway covariates of rows with several possible pathways
#'
#' A covariate derived from the pathway (see [.edt_pathway_covariates()]) is
#' unknown for a row with more than one possible pathway. The row takes the
#' value of its first possible pathway, which is the pathway of its own row
#' in [.edt_pathway_rows()]. A row with one possible pathway and no
#' recorded value takes that pathway's value.
#' @param data An `epidist_tree_model`.
#' @param covs The covariates the model uses.
#' @return `data` with the derived covariates of these rows filled in.
#' @keywords internal
.edt_fill_pathway_covariates <- function(data, covs) {
  if (!isTRUE(attr(data, "edt_open"))) {
    return(data)
  }
  derived <- .edt_pathway_covariates(data, covs)
  values <- attr(derived, "values")
  several <- bitwAnd(data$edt_paths, data$edt_paths - 1L) > 0L
  for (v in derived) {
    set <- several | is.na(data[[v]])
    fill <- values[[v]][data$edt_pathway[set]]
    data[[v]][set] <- .edt_as_column(fill, data[[v]])
  }
  return(data)
}

#' Values of a covariate in the type of its column
#' @param values A vector of values.
#' @param column The column they go in.
#' @return `values` without names, as a factor with the levels of `column` or
#'   as numbers if `column` is one.
#' @keywords internal
.edt_as_column <- function(values, column) {
  values <- unname(values)
  if (is.factor(column)) {
    return(factor(values, levels = levels(column)))
  }
  if (is.numeric(column)) {
    return(as.numeric(values))
  }
  return(values)
}

#' Give each individual a row for each pathway
#'
#' When a parameter uses a covariate derived from the pathway, each
#' individual's parameters differ by pathway. Each individual then has one
#' row for each pathway, with that pathway's covariates. The row of the
#' individual's own pathway (for a row with several possible pathways, its
#' first) keeps its count, and the others have a count of `0`. Rows of the
#' same individual share `edt_unit`.
#' @param agg Aggregated model data.
#' @param derived Output of [.edt_used_pathway_covariates()].
#' @param n_g The number of pathways.
#' @return `agg` with the rows for each pathway, and `edt_unit`.
#' @keywords internal
.edt_pathway_rows <- function(agg, derived, n_g) {
  agg$edt_unit <- seq_len(nrow(agg))
  if (length(derived) == 0) {
    return(agg)
  }
  values <- attr(derived, "values")
  out <- lapply(seq_len(n_g), function(k) {
    x <- agg
    other <- x$edt_pathway != k
    x$n[other] <- 0
    x$edt_pathway <- k
    for (v in derived) {
      x[[v]] <- .edt_as_column(rep(values[[v]][k], nrow(x)), x[[v]])
    }
    return(x)
  })
  out <- do.call(rbind, out)
  return(out[order(out$edt_unit, out$n == 0), , drop = FALSE])
}

#' Sum the rows of a data set that share every model column
#' @param data An `epidist_tree_model`.
#' @param by_cols The columns rows must share.
#' @return A data frame with `by_cols` and `n`, the number of individuals.
#' @keywords internal
.edt_aggregate <- function(data, by_cols) {
  # A subset of the columns is not a valid model, so work on a plain data
  # frame.
  data <- as.data.frame(data)
  agg <- stats::aggregate(
    data["n"],
    by = data[by_cols], FUN = sum, drop = TRUE
  )
  return(agg[c(by_cols, "n")])
}

#' Sort aggregated rows into strata
#'
#' Rows sharing covariates share every distributional parameter, so the
#' delay distributions are computed once per stratum. The normaliser and
#' the range of wrong dates also depend on the row's root window, and on
#' whether it is censored. Rows are sorted by stratum, so a threaded slice
#' touches few strata. Strata are ordered by each delay's pmf, fewest pmfs
#' first, so neighbouring strata share most of them and the lpmf rebuilds a
#' delay's pmf only when it changes.
#' @param agg Aggregated rows from [.edt_aggregate()].
#' @param data The `epidist_tree_model` behind them.
#' @param formula The model formula.
#' @param covs The covariates that split rows into strata.
#' @param blocks The block of each row, from [.edt_unit_blocks()], or `NULL`
#'   when the rows are not in blocks.
#' @return A list with the sorted `rows`, which have `edt_stratum`, the first
#'   row of each stratum `srow`, the pmf of each delay in each stratum `spmf`
#'   and the `block` of each sorted row.
#' @keywords internal
.edt_order_strata <- function(agg, data, formula, covs, blocks = NULL) {
  key <- .edt_key(c(covs, "edt_win", "edt_ewin"), agg)
  key <- paste(key, .edt_is_inf(agg$edt_tobs), sep = "\r")
  # A stratum is split by block, as a slice holds whole blocks and each
  # stratum's rows in it must be contiguous.
  if (is.null(blocks)) blocks <- rep(1L, nrow(agg))
  seg <- paste(blocks, key, sep = "\r")
  # Each delay's pmf depends only on the covariates of its own parameters.
  dkey <- lapply(.edt_delay_vars(data, formula, covs), .edt_key, data = agg)
  first <- function(k) {
    return(match(k, unique(k)))
  }
  n_pmf <- vapply(dkey, function(k) length(unique(k)), integer(1))
  ord <- do.call(
    order,
    c(list(blocks), lapply(dkey[order(n_pmf)], first), list(first(key)))
  )
  agg <- agg[ord, , drop = FALSE]
  key <- seg[ord]
  rownames(agg) <- NULL
  agg$edt_stratum <- match(key, unique(key))
  srow <- match(unique(key), key)
  spmf <- vapply(
    dkey, function(k) first(k[ord])[srow], integer(length(srow))
  )
  return(list(
    rows = agg, srow = srow, spmf = matrix(spmf, nrow = length(srow)),
    block = blocks[ord]
  ))
}

#' Rows in a block of rows per pathway
#' @param data An `epidist_tree_model` after
#'   [epidist::epidist_transform_data_model()].
#' @return The number of rows in each block, or `0` when the rows are not in
#'   blocks.
#' @keywords internal
.edt_block_size <- function(data) {
  blocks <- attr(data, "edt_blocks")
  return(if (is.null(blocks)) 0L else as.integer(blocks[["size"]]))
}

#' Threading that cuts the rows into whole blocks
#'
#' @param threads The `threads` argument, a number or a [brms::threading()]
#'   object.
#' @param blocks The attribute `edt_blocks` of the data, the number of
#'   blocks and their size.
#' @return A [brms::threading()] object whose grainsize is the block size
#'   and that uses the static partitioner.
#' @keywords internal
.edt_block_threading <- function(threads, blocks) {
  if (is.null(blocks)) {
    return(NULL)
  }
  n <- if (inherits(threads, "brmsthreads")) threads$threads else threads
  size <- as.integer(blocks[["size"]])
  # A grainsize the user gives is rounded up to whole blocks.
  grain <- if (inherits(threads, "brmsthreads") &&
    !is.null(threads$grainsize)) {
    size * ceiling(threads$grainsize / size)
  } else {
    size
  }
  return(brms::threading(n, grainsize = as.integer(grain), static = TRUE))
}

#' Blocks of whole individuals
#'
#' With a row per pathway an individual's rows must be in one slice of
#' `reduce_sum`, which cuts its range by halving until a piece is no longer
#' than the grainsize. A range of a block size times a power of two, cut
#' with the block size as the grainsize, is cut into whole blocks. Each
#' individual is in one of `nb` blocks, a power of two.
#' @param agg Aggregated model data with `edt_unit`.
#' @param nb_max Largest number of blocks.
#' @return A list with the `block` of each row and the number of blocks `nb`.
#' @keywords internal
.edt_unit_blocks <- function(agg, nb_max = 16L) {
  unit <- agg$edt_unit
  ids <- unique(unit)
  nb <- 2L^floor(log2(max(1, min(nb_max, length(ids)))))
  per <- ceiling(length(ids) / nb)
  return(list(
    block = as.integer(ceiling(match(unit, ids) / per)), nb = as.integer(nb)
  ))
}

#' Lay rows out in equal blocks
#'
#' Adds the rows with no individual, the root window rows and padding rows
#' that hold nothing, to the end of each block, so every block has the same
#' number of rows and there is a power of two of them. The rows of a
#' stratum, which are also by block, stay contiguous. The padding rows have
#' `edt_unit` `-1` and no individuals, so they add nothing.
#' @param agg The rows of the individuals, then the window rows.
#' @param block The block of each row of individuals.
#' @param nb Number of blocks.
#' @return A list with the `rows` in block order and the `size` of each block.
#' @keywords internal
.edt_block_layout <- function(agg, block, nb) {
  wind <- setdiff(seq_len(nrow(agg)), seq_along(block))
  per <- max(1L, ceiling(length(wind) / nb))
  wblock <- pmin(nb, ceiling(seq_along(wind) / per))
  members <- lapply(seq_len(nb), function(b) {
    return(c(which(block == b), wind[wblock == b]))
  })
  size <- max(lengths(members))
  pad <- agg[if (length(wind) > 0) wind[1] else 1L, , drop = FALSE]
  pad$n <- 0
  pad$edt_unit <- -1L
  # Rows that hold nothing take the stratum of the last row of individuals
  # before them, so strata stay in order down the data.
  last <- 1L
  pieces <- vector("list", nb)
  for (b in seq_len(nb)) {
    x <- agg[members[[b]], , drop = FALSE]
    real <- which(block == b)
    if (length(real) > 0) last <- max(agg$edt_stratum[real])
    x$edt_stratum[!seq_len(nrow(x)) %in% seq_along(real)] <- last
    fill <- size - nrow(x)
    if (fill > 0) {
      x <- rbind(x, pad[rep(1L, fill), , drop = FALSE])
      x$edt_stratum[is.na(x$edt_stratum) | x$edt_unit == -1L] <- last
    }
    pieces[[b]] <- x
  }
  out <- do.call(rbind, pieces)
  rownames(out) <- NULL
  return(list(rows = out, size = size))
}

#' Key of each row from some of its columns
#' @param data A data frame.
#' @param cols Column names.
#' @return A character vector, `"1"` for every row without columns.
#' @keywords internal
.edt_key <- function(cols, data) {
  if (length(cols) == 0) {
    return(rep("1", nrow(data)))
  }
  return(do.call(paste, c(unname(as.list(data[cols])), sep = "\r")))
}

#' Covariates each delay's pmf depends on
#'
#' The covariates of the formulas of the delay's own parameters, and with
#' `primary = "expgrowth"` those of `pgrowth`, which shapes every pmf. A
#' non-linear formula takes every covariate.
#' @param data An `epidist_tree_model`.
#' @param formula The model formula.
#' @param covs Every covariate of the model.
#' @return A list with the covariates of each delay.
#' @keywords internal
.edt_delay_vars <- function(data, formula, covs) {
  bterms <- brms::brmsterms(formula)$dpars
  vars_of <- function(dpars) {
    out <- lapply(dpars, function(dp) {
      bt <- bterms[[dp]]
      if (is.null(bt)) {
        return(character(0))
      }
      if (!inherits(bt, "btl")) {
        return(covs)
      }
      return(intersect(all.vars(bt$allvars), covs))
    })
    return(unique(unlist(out)))
  }
  primary <- epidist::epidist_primary(.edt_primary_name(data))
  spec <- .edt_dpar_spec(data)
  return(lapply(spec$delay, function(dpars) {
    return(vars_of(c(dpars, primary$dpars)))
  }))
}

#' Default priors of the `epidisttree` model
#'
#' The one place the model's default priors are set, on the link scale of
#' each parameter. They are listed in [as_epidist_tree_model()].
#' @return A named list of prior strings: `delay_mu`, `delay_other`,
#'   `perror`, `errorscale`, `errorsd`, `errortheta` (each mixing weight),
#'   `pmiss`, `offset` (each per-event offset of `perror` and `pmiss`),
#'   `ppath` (each pathway probability parameter), `pgrowth` and
#'   `lroot_sds`.
#' @keywords internal
.edt_priors <- function() {
  return(list(
    delay_mu = "normal(1.5, 1)",
    delay_other = "normal(0, 1)",
    perror = "normal(-3, 1)",
    errorscale = "normal(log(3), 0.5)",
    errorsd = "normal(log(3), 0.5)",
    errortheta = "logistic(0, 1)",
    pmiss = "normal(-2, 1.5)",
    offset = "normal(0, 1)",
    ppath = "logistic(0, 1)",
    pgrowth = "normal(0, 0.25)",
    lroot_sds = "normal(0, 1)"
  ))
}

#' Default initial values for a `epidisttree` fit
#'
#' A chain that starts with a high probability of wrong dates or of missing
#' events can stay where every recorded date is wrong, or every event is
#' missing, as `brms` starts each parameter uniformly between `-2` and `2`
#' on the unconstrained scale. So the intercepts of `perror` and `pmiss`
#' and of their per-event offsets start within `0.5` of their prior means,
#' each chain at a different value. Every other parameter starts as `brms`
#' sets it. An `init` given to [epidist::epidist()] is kept.
#'
#' When a parameter uses a covariate derived from the pathway, each
#' individual has a row for each pathway (see [.edt_pathway_rows()]). The
#' likelihood of an individual then needs all of its rows, so the rows are
#' in blocks of whole individuals and `threads` cuts whole blocks (see
#' [.edt_block_layout()]). The data of a fit do not keep the blocks, so
#' `update()` with `threads` drops them with a message.
#'
#' The sampler adapts a dense metric, `metric = "dense_e"`, rather than the
#' diagonal one of `brms`. The parameters of the model are strongly
#' correlated, for example the delay parameters and the root curve, and a
#' dense metric takes the correlation into account, which cuts the steps per
#' draw several times over. The metric is estimated from the draws of the
#' last slow window of warm-up, which is 500 draws in the default warm-up of
#' 1000 iterations. Estimating a covariance matrix needs many more draws
#' than parameters, so the dense metric is only the default when the model
#' has at most 50 sampled parameters, counted as `brms`
#' counts them, with their random effects and spline coefficients. A larger
#' model keeps the diagonal metric and says how to change it. Stan shrinks
#' its dense estimate towards the diagonal, so 50 is a cautious line. A user
#' with more parameters, such as a district random effect on every delay, can
#' still pass `metric = "dense_e"` and check the divergences. A `metric` the
#' user gives, or a `metric` in the `control` of the `rstan` backend, is
#' always kept. The default applies to the model at any `quad_nodes`. The
#' latent time model keeps the diagonal metric.
#'
#' When the dense metric is the default and no `adapt_delta` is given, the
#' sampler uses `adapt_delta = 0.9` rather than the `0.8` of `brms`. The
#' dense metric lets the sampler take longer steps, and the higher target
#' acceptance rate keeps the steps small enough in the narrow parts of the
#' posterior. An `adapt_delta` the user gives, as an argument or in
#' `control`, is always kept. A fit with a `metric` the user gives, and the
#' latent time model, keep the `adapt_delta` of `brms`.
#'
#' @inheritParams epidist::epidist_fit_args
#' @param family The model's family, from [epidist::epidist_family()].
#' @param formula The model's formula, from [epidist::epidist_formula()].
#' @param ... Not used.
#' @returns `args`, with `init` set to a list with the initial values of
#'   each chain when the user gave none, with the sampler's metric, and
#'   `adapt_delta` when the metric is the default dense one, set when the
#'   user gave none, and with `threads` set to cut whole blocks of rows when
#'   the model has rows per pathway. When `args` has `newdata`, as from
#'   `update()`, it is transformed for the model and `stanvars` is set to
#'   the Stan data for its rows.
#' @family epidisttree_model
#' @method epidist_fit_args epidist_tree_model
#' @importFrom epidist epidist_fit_args
#' @export
epidist_fit_args.epidist_tree_model <- function(data, args, family,
                                                formula, ...) {
  chains <- .edt_init_chains(data, args)
  refit <- .edt_refit(data, args, family, formula)
  data <- refit$data
  args <- refit$args
  # A fit's data, as `update()` passes, hold the pathway of each row but
  # not its individual, so the rows per pathway are found from the formula.
  pathway_rows <- .edt_has_pathway_rows(data) ||
    (is.null(data[["edt_unit"]]) && length(.edt_data_pathway_covariates(
      data, formula, .edt_family_info(family)$structure$pathways
    )) > 0)
  if (!is.null(args$threads) && pathway_rows) {
    blocks <- attr(data, "edt_blocks")
    if (is.null(blocks)) {
      cli_inform(c(
        "Fitting without threading.",
        i = "Each individual has a row for each pathway, and threading needs
        the rows laid out in blocks of whole individuals, which the data of
        a fit do not keep. Fit the model data again to thread."
      ))
    }
    args$threads <- .edt_block_threading(args$threads, blocks)
  }
  args <- .edt_default_metric(data, args, family, formula)
  if (!is.null(args$init)) {
    return(args)
  }
  means <- .edt_init_means(data, family, formula)
  if (length(means) == 0) {
    return(args)
  }
  # Spread evenly over the half-unit around each mean.
  args$init <- .edt_chain_init(chains, function(chain, n) {
    x <- if (n > 1) (chain - 1) / (n - 1) - 0.5 else 0
    return(as.list(means + x))
  })
  return(args)
}

#' The number of chains to give starting values for
#' @inheritParams epidist_fit_args.epidist_tree_model
#' @return The number of chains, or `NULL` when `update()` keeps the number
#'   of the original fit, which it does not pass on.
#' @keywords internal
.edt_init_chains <- function(data, args) {
  updating <- !is.null(args$newdata) || is.null(attr(data, "structure"))
  if (is.null(args$chains) && !updating) {
    return(4L)
  }
  return(args$chains)
}

#' Starting values for each chain
#' @param chains Output of [.edt_init_chains()].
#' @param values A function of the chain and the number of chains that
#'   returns the chain's starting values as a named list.
#' @return A list with an element for each chain. When `chains` is `NULL`, a
#'   function of the chain, which Stan calls for as many chains as it runs.
#'   It spreads the chains as four are, and starts again after the fourth.
#' @keywords internal
.edt_chain_init <- function(chains, values) {
  if (is.null(chains)) {
    return(function(chain_id = 1L) {
      return(values((chain_id - 1L) %% 4L + 1L, 4L))
    })
  }
  return(lapply(seq_len(chains), values, n = chains))
}

#' Most sampled parameters for which a dense metric is the default
#'
#' The sampler estimates a dense metric from the draws of the last slow
#' window of warm-up, which is 500 draws in the default warm-up of 1000
#' iterations. A covariance matrix of `d` parameters needs many more draws
#' than `d`, so that its estimate is not dominated by noise. We ask for
#' at least 10 draws for each parameter, which is 50 parameters.
#' @keywords internal
.edt_dense_max_pars <- 50L

#' Set the sampler's metric when the user has not
#'
#' The metric is `"dense_e"` when the model has at most
#' `.edt_dense_max_pars` sampled parameters, and the diagonal one of
#' `brms` otherwise, with a message. The latent time model sets its own
#' metric before this is called.
#' @inheritParams epidist_fit_args.epidist_tree_model
#' @return `args`, with `metric`, or `control$metric` for the `rstan`
#'   backend, set when the user gave none and the model is small enough.
#' @keywords internal
.edt_default_metric <- function(data, args, family, formula) {
  if (!is.null(.edt_user_metric(args))) {
    return(args)
  }
  n_pars <- .edt_n_sampled_pars(data, family, formula)
  if (is.na(n_pars)) {
    return(args)
  }
  max_pars <- .edt_dense_max_pars
  if (n_pars > max_pars) {
    cli_inform(c(
      "Sampling with a diagonal metric.",
      i = "The model has {n_pars} sampled parameters, more than the
      {.val {max_pars}} that the default warm-up can estimate a
      dense metric for.",
      " " = "Pass {.code metric = \"dense_e\"}, or {.code control =
      list(metric = \"dense_e\")} for the {.code rstan} backend, to
      {.fn epidist::epidist} to use a dense metric."
    ))
    return(args)
  }
  args <- .edt_with_metric(args, "dense_e")
  return(.edt_default_adapt_delta(args))
}

#' Set `adapt_delta` to 0.9 when the user has not
#'
#' Used with the default dense metric. The `cmdstanr` backend takes
#' `adapt_delta` and the `rstan` backend takes it in `control`.
#' @inheritParams .edt_user_metric
#' @return `args` with `adapt_delta` set unless the user gave one.
#' @keywords internal
.edt_default_adapt_delta <- function(args) {
  if (!is.null(args$adapt_delta %||% args$control$adapt_delta)) {
    return(args)
  }
  backend <- args$backend %||% getOption("brms.backend", "rstan")
  if (identical(backend, "cmdstanr")) {
    args$adapt_delta <- 0.9
  } else {
    args$control <- c(args$control, list(adapt_delta = 0.9))
  }
  return(args)
}

#' The metric a user gave to the sampler, if any
#' @param args The arguments for [brms::brm()].
#' @return The metric as a string, or `NULL`.
#' @keywords internal
.edt_user_metric <- function(args) {
  return(args$metric %||% args$control$metric)
}

#' Set the metric in the arguments for the sampler
#'
#' The `cmdstanr` backend takes `metric` and the `rstan` backend takes it in
#' `control`.
#' @inheritParams .edt_user_metric
#' @param metric The metric, `"diag_e"`, `"dense_e"` or `"unit_e"`.
#' @return `args` with the metric set.
#' @keywords internal
.edt_with_metric <- function(args, metric) {
  backend <- args$backend %||% getOption("brms.backend", "rstan")
  if (identical(backend, "cmdstanr")) {
    args$metric <- metric
  } else {
    args$control <- c(args$control, list(metric = metric))
  }
  return(args)
}

#' Count the parameters the sampler draws
#'
#' Read from the parameters that the `brms` model declares in Stan, with
#' their sizes from its Stan data, so every term of a formula counts. The
#' priors are those of `brms`, as a method for [epidist::epidist_fit_args()]
#' is not given the prior.
#' @inheritParams epidist_fit_args.epidist_tree_model
#' @return The number of parameters, or `NA` with a warning if they could
#'   not be counted.
#' @keywords internal
.edt_n_sampled_pars <- function(data, family, formula) {
  return(tryCatch(
    {
      data <- as.data.frame(data)
      code <- brms::make_stancode(formula, data = data, family = family)
      sdata <- brms::make_standata(formula, data = data, family = family)
      sizes <- vapply(
        .edt_parameter_declarations(code), .edt_declared_size, numeric(1),
        sdata = sdata
      )
      as.integer(sum(sizes))
    },
    error = function(e) {
      cli::cli_warn(c(
        "Sampling with a diagonal metric, as the sampled parameters could
        not be counted.",
        i = "Give {.arg metric} to {.fn epidist::epidist} to choose it."
      ), parent = e)
      return(NA_integer_)
    }
  ))
}

#' The declarations in the parameters block of a Stan program
#' @param code The Stan code of a `brms` model.
#' @return A character vector with a declaration in each element, without
#'   comments and bounds.
#' @keywords internal
.edt_parameter_declarations <- function(code) {
  code_lines <- strsplit(as.character(code), "\n", fixed = TRUE)[[1]]
  opens <- grep("^parameters *\\{", code_lines)
  closes <- which(code_lines == "}")
  inside <- seq(opens + 1L, closes[closes > opens][1] - 1L)
  block <- sub("//.*", "", code_lines[inside])
  out <- strsplit(paste(block, collapse = " "), ";", fixed = TRUE)[[1]]
  out <- trimws(gsub("<[^>]*>", "", out))
  return(out[nzchar(out)])
}

#' Number of unconstrained values in a declared Stan parameter
#'
#' A simplex has one fewer than its length, as it sums to one, and a
#' correlation matrix has one for each pair.
#' @param declaration An element of [.edt_parameter_declarations()].
#' @param sdata The Stan data, which hold the sizes.
#' @return A number, or an error for a type that is not known.
#' @keywords internal
.edt_declared_size <- function(declaration, sdata) {
  # Sizes can have an index of their own, as in `simplex[Jmo[1]]`.
  sizes <- "\\[((?:[^\\[\\]]|\\[[^\\[\\]]*\\])*)\\]"
  found <- regmatches(declaration, gregexpr(sizes, declaration, perl = TRUE))
  dims <- lapply(found[[1]], function(size) {
    values <- paste0("c(", substr(size, 2, nchar(size) - 1), ")")
    return(as.numeric(eval(str2lang(values), sdata, baseenv())))
  })
  copies <- 1
  if (startsWith(declaration, "array")) {
    copies <- prod(dims[[1]])
    dims <- dims[-1]
    declaration <- sub(paste0("^array", sizes, " *"), "", declaration,
      perl = TRUE
    )
  }
  type <- sub("[^a-z_].*", "", declaration)
  n <- if (length(dims) > 0) dims[[1]] else 1
  n_cor <- n[1] * (n[1] - 1) / 2
  each <- switch(type,
    real = 1,
    vector = ,
    row_vector = ,
    ordered = ,
    positive_ordered = ,
    matrix = prod(n),
    simplex = n - 1,
    corr_matrix = ,
    cholesky_factor_corr = n_cor,
    cov_matrix = n_cor + n[1],
    cli_abort("Unknown type of parameter {.val {type}}.")
  )
  return(copies * each)
}

#' Prior means of the intercepts that start a `epidisttree` fit
#'
#' The intercepts of `perror` and `pmiss` and of their per-event offsets,
#' named as in the Stan code, for those the model estimates.
#' @inheritParams epidist_fit_args.epidist_tree_model
#' @return A named numeric vector.
#' @keywords internal
.edt_init_means <- function(data, family, formula) {
  # From the family, as `update()` passes the fit's data without attributes.
  offsets <- .edt_offset_dpars(.edt_family_info(family)$structure$events)
  median_of <- function(dpar) {
    return(.edt_prior_quantile(.edt_priors()[[dpar]], 0.5))
  }
  mean_of <- c(
    perror = median_of("perror"), pmiss = median_of("pmiss"),
    stats::setNames(
      rep(median_of("offset"), length(unlist(offsets))), unlist(offsets)
    )
  )
  prior <- brms::default_prior(
    formula,
    data = as.data.frame(data), family = family
  )
  free <- prior$dpar[
    prior$class == "Intercept" & !nzchar(prior$coef) &
      prior$dpar %in% names(mean_of)
  ]
  free <- unique(free)
  return(stats::setNames(mean_of[free], sprintf("Intercept_%s", free)))
}

#' Whether model data have a row for each pathway of an individual
#' @param data Model data after [epidist::epidist_transform_data()].
#' @return `TRUE` or `FALSE`.
#' @keywords internal
.edt_has_pathway_rows <- function(data) {
  unit <- data[["edt_unit"]]
  return(!is.null(unit) && anyDuplicated(unit[unit > 0]) > 0)
}

#' Default priors for the `epidisttree` model
#'
#' The priors of every delay's parameters, the error and missingness
#' probabilities and their offsets, the error family, and `pgrowth` and the
#' root curve where the model has them. They are listed in
#' [as_epidist_tree_model()]. Change them with the `prior` argument of
#' [epidist::epidist()].
#'
#' @inheritParams epidist::epidist_model_prior
#' @param formula The model's formula, from [epidist::epidist_formula()].
#' @param ... Not used.
#' @returns A `brmsprior` object.
#' @family epidisttree_model
#' @method epidist_model_prior epidist_tree_model
#' @importFrom epidist epidist_model_prior
#' @export
epidist_model_prior.epidist_tree_model <- function(data, formula, ...) {
  spec <- .edt_dpar_spec(data)
  defaults <- .edt_priors()
  intercept <- function(dpar, prior = defaults[[dpar]]) {
    return(brms::prior_string(prior, class = "Intercept", dpar = dpar))
  }
  # Every offset gets a prior here. epidist drops the priors of those the
  # formula fixes.
  prior <- c(
    list(
      .edt_delay_priors(attr(data, "delays")), intercept("perror"),
      intercept("pmiss")
    ),
    lapply(spec$error$sizes, intercept),
    lapply(spec$error$theta[-1], intercept, prior = defaults$errortheta),
    lapply(unlist(spec$offsets), intercept, prior = defaults$offset),
    lapply(spec$ppath, intercept, prior = defaults$ppath)
  )
  if ("pgrowth" %in% spec$dpars) {
    prior <- c(prior, list(intercept("pgrowth")))
  }
  if ("lroot" %in% spec$dpars) {
    prior <- c(prior, .edt_curve_priors(formula, defaults$lroot_sds))
  }
  return(Reduce(`+`, prior))
}

#' The default formula of the root curve
#'
#' Four basis functions, as a curve's window has at least four days.
#' @return The `lroot` formula.
#' @keywords internal
.edt_default_lroot <- function() {
  return(lroot ~ s(root_day, k = 4))
}

#' Default priors of the root curve
#'
#' Each curve is normalised over its window, so its level has no effect and
#' its intercept is fixed at zero. Smooths get the default prior on their
#' standard deviation. `brms` rejects a prior on a class the model lacks,
#' so each is set only when the `lroot` formula has it.
#' @param formula The model formula.
#' @param sds Prior on the smooths' standard deviation.
#' @return A list of `brmsprior` objects.
#' @keywords internal
.edt_curve_priors <- function(formula, sds) {
  f <- formula$pforms$lroot
  # A prior asked for without a formula, as epidist_model_prior() allows,
  # is for the default curve.
  if (is.null(f)) {
    f <- .edt_default_lroot()
  }
  out <- list()
  if (attr(stats::terms(f), "intercept") == 1L) {
    out <- c(out, list(
      brms::prior_string("constant(0)", class = "Intercept", dpar = "lroot")
    ))
  }
  if ("sm" %in% names(.edt_formula_parts(f))) {
    out <- c(out, list(
      brms::prior_string(sds, class = "sds", dpar = "lroot")
    ))
  }
  return(out)
}

#' The `epidisttree` likelihood as Stan code for `brms`
#'
#' The Stan functions of the likelihood and the data it needs, as `brms`
#' stan variables.
#'
#' @inheritParams epidist::epidist_stancode
#' @param family The model's family, from [epidist::epidist_family()].
#' @param formula The model's formula, from [epidist::epidist_formula()].
#' @param ... Not used.
#' @returns A `stanvars` object.
#' @family epidisttree_model
#' @method epidist_stancode epidist_tree_model
#' @importFrom epidist epidist_stancode
#' @export
epidist_stancode.epidist_tree_model <- function(
  data,
  family = epidist::epidist_family(data),
  formula = epidist::epidist_formula(data, family, mu ~ 1),
  ...
) {
  data <- .edt_set_reach(data, family, formula, list(...)$prior)
  st <- attr(data, "structure")
  seq_pairs <- .edt_pairs(st)
  rows <- .edt_row_arrays(data, seq_pairs)
  kids <- .edt_kids(st)
  n_e <- length(st$events)
  # Integer data: scalars, then arrays with their dimensions. The arrays are
  # passed to the lpmf in this order. Six arrays hold several logical arrays
  # side by side, so the lpmf stays under R's 65-argument limit. Each
  # `.edt_pack_*()` helper documents its layout, and `tree_lpmf()` in
  # `tree_lpmf.stan` slices them back into the arguments of
  # `tree_lpmf_impl()` by name.
  scalars <- list(
    edt_G = nrow(st$active), edt_E = ncol(st$active),
    edt_S = nrow(rows$edt_strata), edt_K = nrow(attr(data, "delays")),
    edt_D = max(attr(data, "max_delay")),
    edt_entry = .edt_entry_index(attr(data, "entry"), st),
    edt_error_reach = .edt_error_reach_of(data),
    edt_P = nrow(seq_pairs$pairs), edt_NL = nrow(rows$edt_lags),
    edt_NR = nrow(rows$edt_tails), edt_NB = nrow(rows$edt_lagid),
    edt_NF = as.integer(nrow(st$active) * 2L^ncol(st$active)),
    edt_NC = nrow(rows$edt_cix),
    edt_NU = nrow(rows$edt_crow)
  )
  arrays <- list(
    edt_tree = list(.edt_pack_tree(st), "edt_G, 4, edt_E"),
    edt_depth = list(as.array(st$depth), "edt_G"),
    edt_reach = list(
      as.array(.edt_reach(st, attr(data, "max_delay"))), "edt_G"
    ),
    edt_Dk = list(as.array(unname(attr(data, "max_delay"))), "edt_K"),
    # Data rather than a literal, so the Stan code does not depend on it.
    edt_entry_reach = list(
      c(scalars$edt_entry, scalars$edt_error_reach, .edt_block_size(data)),
      "3"
    ),
    edt_strata = list(rows$edt_strata, "edt_S, 3 + edt_G + edt_K"),
    edt_pairs = list(seq_pairs$pairs, "edt_P, 2"),
    edt_pair = list(seq_pairs$index, "edt_G, edt_E"),
    edt_closed = list(as.array(seq_pairs$closed), "edt_G"),
    edt_lags = list(rows$edt_lags, "edt_NL, 2"),
    edt_tails = list(rows$edt_tails, "edt_NR, 2"),
    edt_lagid = list(rows$edt_lagid, "edt_NB, edt_NB"),
    edt_tailid = list(rows$edt_tailid, "edt_NB, edt_NB + 1"),
    edt_cix = list(
      rows$edt_cix, sprintf("edt_NC, %d + edt_E", ncol(rows$edt_cix) - n_e)
    ),
    edt_basis = list(rows$edt_basis, "edt_NC, 4, 5"),
    edt_crow = list(rows$edt_crow, "edt_NU, 7"),
    edt_kb = list(.edt_pack_kids(kids), "edt_G, 2, edt_E"),
    edt_cmp = list(rows$edt_cmp, "N, 4"),
    edt_uppers = list(rows$edt_uppers, "N, edt_E")
  )
  sv <- .edt_data_stanvars(data, scalars, arrays) +
    .edt_primary_params_stanvar() +
    # With threading brms passes `start` and `end` to the likelihood. Without
    # it, the likelihood takes every row.
    brms::stanvar(
      block = "model", position = "start",
      scode = "int start = 1;\n  int end = N;"
    )
  if (identical(attr(data, "primary"), "curve")) {
    sv <- sv + .edt_stan_lq(data, formula, family)
  }
  return(sv)
}

#' The Stan functions and integer data of a model
#' @param data An `epidist_tree_model` after
#'   [epidist::epidist_transform_data_model()].
#' @param scalars A named list of integers.
#' @param arrays A named list. Each element is a list of an integer array and
#'   its Stan dimensions, in terms of `N`, the number of rows, and the names
#'   of `scalars`.
#' @return A `stanvars` object with the functions, then `scalars` and
#'   `arrays` in their order.
#' @keywords internal
.edt_data_stanvars <- function(data, scalars, arrays) {
  sizes <- c(scalars, list(N = nrow(data)))
  return(Reduce(`+`, c(
    list(
      .edt_version_stanvar(),
      brms::stanvar(block = "functions", scode = .edt_pcd_stan_functions()),
      brms::stanvar(block = "functions", scode = .edt_stan_functions()),
      brms::stanvar(block = "functions", scode = .edt_stan_lpmf(data))
    ),
    lapply(names(scalars), function(name) {
      return(brms::stanvar(
        x = scalars[[name]], name = name, scode = sprintf("int %s;", name)
      ))
    }),
    unname(Map(function(name, a) {
      return(.edt_int_array_stanvar(a[[1]], name, a[[2]], sizes))
    }, names(arrays), arrays))
  )))
}

#' The empty parameters of the primary event distribution
#' @return A `stanvars` object.
#' @keywords internal
.edt_primary_params_stanvar <- function() {
  return(brms::stanvar(
    block = "tdata", scode = "array[0] real primary_params;",
    pll_args = "data array[] real primary_params"
  ))
}

#' The Stan arrays that depend on the rows of the data
#'
#' [.edt_prep_arrays()] builds them again for the rows predictions are made
#' for, as `brms` keeps those of the fitted rows.
#' @param data An `epidist_tree_model` after
#'   [epidist::epidist_transform_data_model()].
#' @param seq_pairs Output of [.edt_pairs()].
#' @return A named list of integer arrays.
#' @keywords internal
.edt_row_arrays <- function(data, seq_pairs) {
  st <- attr(data, "structure")
  comp <- .edt_components(data)
  ix <- .edt_data_index(comp$data)
  tabs <- .edt_tables(
    st, nrow(attr(data, "delays")), any(ix$far == 0L),
    seq_pairs
  )
  return(list(
    edt_strata = .edt_pack_strata(.edt_strata(data, comp)),
    edt_lags = tabs$lags, edt_tails = tabs$tails,
    edt_lagid = tabs$lagid, edt_tailid = tabs$tailid,
    edt_cix = .edt_pack_cix(ix),
    edt_basis = .edt_pack_basis(ix$basis, ix$offset),
    edt_crow = .edt_pack_crow(comp, ix),
    edt_cmp = comp$cmp,
    edt_uppers = .edt_model_dates(data, "edt_u")
  ))
}

#' Strata's ranges, pathways and pmfs as one array
#' @param strata The output of [.edt_strata()].
#' @return An integer matrix with a row for each stratum and, side by side,
#'   columns 1 to 3 for `range`, then one column per pathway for `paths`,
#'   then one column per delay for `pmf`.
#' @keywords internal
.edt_pack_strata <- function(strata) {
  return(cbind(strata$range, strata$paths, strata$pmf))
}

#' The closed form's per-component indices as one array
#' @param ix The output of [.edt_data_index()].
#' @return An integer matrix with a row for each component and, side by side,
#'   `mpat` and the tables of the children of the root `kmsg` (together
#'   columns 1 to 3 plus the `kmsg` columns), the root range (2 columns),
#'   then the closed form columns `cfcol` (one per event).
#' @keywords internal
.edt_pack_cix <- function(ix) {
  return(cbind(ix$mpat, ix$kmsg, ix$root, ix$cfcol))
}

#' Each component's keys and each individual's components as one array
#' @param comp The output of [.edt_components()].
#' @param ix The output of [.edt_data_index()].
#' @return An integer matrix with a row for each component and seven
#'   columns. The columns are the pathway (1), whether it is possible (2),
#'   its closed form index or 0 (3), the keys of its far and late messages
#'   (4 and 5), the component of each individual in turn (6, the `unit`
#'   array) and whether its closed form is scoped (7).
#' @keywords internal
.edt_pack_crow <- function(comp, ix) {
  return(cbind(
    comp$crow,
    .edt_scatter(cbind(ix$far, ix$late), comp$crow[, 3]),
    comp$unit,
    .edt_scatter(cbind(ix$scoped), comp$crow[, 3])
  ))
}

#' A pathway structure's per-event matrices as one array
#' @param st The tree structure from [.edt_delay_structure()].
#' @return A pathways by 4 by events array holding `active`, `parent`,
#'   `pdelay` and `order` in turn.
#' @keywords internal
.edt_pack_tree <- function(st) {
  out <- array(0L, c(dim(st$active)[1], 4L, dim(st$active)[2]))
  out[, 1, ] <- st$active
  out[, 2, ] <- st$parent
  out[, 3, ] <- st$pdelay
  out[, 4, ] <- st$order
  return(out)
}

#' The closed form's basis and offsets as one array
#' @param basis,offset Arrays with a row for each component of a possible
#'   pathway, from [.edt_data_index()].
#' @return An array with `basis` in rows 1 and 2 of its second dimension
#'   and `offset` in rows 3 and 4.
#' @keywords internal
.edt_pack_basis <- function(basis, offset) {
  d <- dim(basis)
  out <- array(0L, c(d[1], 4L, d[3]))
  out[, 1:2, ] <- basis
  out[, 3:4, ] <- offset
  return(out)
}

#' Rows of a matrix for each component
#' @param x A matrix with a row for each component of a possible pathway.
#' @param at The row of `x` for each component, or `0` for none.
#' @return A matrix with a row for each component, `0` where `at` is `0`.
#' @keywords internal
.edt_scatter <- function(x, at) {
  out <- matrix(0L, length(at), ncol(x))
  out[at > 0, ] <- x[at[at > 0], ]
  return(out)
}

#' The pathways of each individual as components
#'
#' A component is one pathway of an individual, with the row whose
#' parameters it takes. Without the pathway probabilities in the model an
#' individual is one component, its own pathway on its own row. With them,
#' an individual has a component for every pathway, as each pathway's
#' probability of being in the line list normalises it. The components of
#' its possible pathways also give its likelihood. They take the row of
#' their pathway when the individual has one (see [.edt_pathway_rows()]),
#' and its own row otherwise.
#'
#' Components are sorted by their row, so the stratum loop of the
#' likelihood finds each row's components together, and listed again by
#' individual. The index arrays of the closed forms are built on the
#' components of possible pathways, so each holds an individual's dates
#' under one pathway.
#' @param data An `epidist_tree_model` after
#'   [epidist::epidist_transform_data()].
#' @return A list with `data`, the components of possible pathways as rows
#'   of `data` with `edt_pathway` set to their pathway; `crow`, a matrix
#'   with each component's pathway, whether it is possible, and its row in
#'   `data` or `0`; `cmp`, a matrix with each row's first component and
#'   number of components, and for the row an individual is counted on,
#'   the first position of its components in `unit` and their number; and
#'   `unit`, the components of each individual in turn.
#' @keywords internal
.edt_components <- function(data) {
  n <- nrow(data)
  n_g <- length(attr(data, "structure")$pathways)
  paths <- data$edt_paths
  if (is.null(paths)) {
    paths <- 2L^(data$edt_pathway - 1L)
  }
  unit <- data[["edt_unit"]]
  if (is.null(unit)) unit <- seq_len(n)
  home <- which(data$n > 0)
  mix <- .edt_mixing(data)
  comps <- do.call(rbind, lapply(home, function(h) {
    if (!mix) {
      return(c(data$edt_pathway[h], h, h, 1L))
    }
    own <- which(unit == unit[h])
    rows <- vapply(seq_len(n_g), function(k) {
      at <- own[data$edt_pathway[own] == k]
      return(if (length(at) == 0) h else at[1])
    }, integer(1))
    possible <- as.integer(bitwAnd(paths[h], 2L^(seq_len(n_g) - 1L)) > 0L)
    return(cbind(seq_len(n_g), rows, h, possible))
  }))
  if (is.null(comps)) comps <- matrix(0L, 0, 4)
  comps <- matrix(as.integer(comps), ncol = 4)
  comps <- comps[order(comps[, 2], comps[, 1]), , drop = FALSE]
  n_c <- tabulate(comps[, 2], nbins = n)
  first <- cumsum(c(1L, n_c))[seq_len(n)]
  by_unit <- order(comps[, 3], comps[, 1])
  n_u <- tabulate(comps[, 3], nbins = n)
  ufirst <- cumsum(c(1L, n_u))[seq_len(n)]
  keep <- comps[, 4] == 1L
  comp <- data[comps[keep, 2], , drop = FALSE]
  comp$edt_pathway <- comps[keep, 1]
  return(list(
    data = comp,
    crow = cbind(comps[, 1], comps[, 4], cumsum(keep) * keep),
    cmp = cbind(as.integer(first), n_c, as.integer(ufirst), n_u),
    unit = as.integer(by_unit)
  ))
}

#' Whether a model mixes over pathways
#'
#' The pathway probabilities are in the model when some `ppath` parameter
#' is not fixed, which is when some row has more than one possible pathway
#' or the formula names one (see [.edt_fixed_dpars()]).
#' @param data An `epidist_tree_model` after
#'   [epidist::epidist_transform_data()].
#' @return `TRUE` or `FALSE`.
#' @keywords internal
.edt_mixing <- function(data) {
  ppath <- .edt_ppath_dpars(attr(data, "structure")$pathways)
  return(length(ppath) > 0 && !all(ppath %in% names(.edt_fixed(data))))
}

#' The root curve as Stan code
#'
#' The log root curves `edt_lq`, one column per curve, each normalised over
#' the root window, are computed once per log density evaluation and passed
#' to every slice of the likelihood, so they work with `reduce_sum`
#' threading. A fixed curve is data. A curve with a formula is the `lroot`
#' predictor on the rows that hold the days of the window, computed by the
#' code `brms` writes for it (see [.edt_lroot_code()]), so any term `brms`
#' allows there works. Its intercept is fixed at zero, as normalising
#' removes it.
#' @param data An `epidist_tree_model` after
#'   [epidist::epidist_transform_data()].
#' @param formula The model formula.
#' @param family The model family.
#' @return A `stanvars` object.
#' @keywords internal
.edt_stan_lq <- function(data, formula, family) {
  W <- attr(data, "edt_W")
  sv <- brms::stanvar(x = W, name = "edt_W", scode = "int edt_W;")
  if (!.edt_smooth_curve(data)) {
    return(sv + brms::stanvar(
      x = matrix(attr(data, "root_lq"), ncol = 1L), name = "edt_lq",
      scode = "matrix[edt_W, 1] edt_lq;", pll_args = "data matrix edt_lq"
    ))
  }
  # The window rows hold no individuals and belong to none.
  in_window <- data$n == 0
  if (!is.null(data[["edt_unit"]])) {
    in_window <- in_window & data[["edt_unit"]] == 0
  }
  rows <- which(in_window)
  rows <- rows[order(data$edt_curve[rows], data$root_day[rows])]
  n_c <- length(unique(data$edt_curve[rows]))
  grid_rows <- matrix(rows, nrow = n_c, byrow = TRUE)
  lroot <- .edt_lroot_code(
    brms::make_stancode(formula, data = data, family = family)
  )
  code <- paste0(
    "  matrix[edt_W, edt_C] edt_lq;\n  {\n",
    "    int edt_NW = edt_C * edt_W;\n",
    "    array[edt_NW] int edt_rows = to_array_1d(edt_grid);\n",
    paste0("    ", lroot, collapse = "\n"),
    "\n    for (c in 1:edt_C) {\n",
    "      edt_lq[:, c] = log_softmax(\n",
    "        edt_lroot[((c - 1) * edt_W + 1):(c * edt_W)]\n",
    "      );\n",
    "    }\n  }"
  )
  return(sv +
    brms::stanvar(x = n_c, name = "edt_C", scode = "int edt_C;") +
    .edt_int_array_stanvar(
      grid_rows, "edt_grid", "edt_C, edt_W", list(edt_C = n_c, edt_W = W)
    ) +
    brms::stanvar(
      block = "tparameters", position = "end", scode = code,
      pll_args = "matrix edt_lq"
    ))
}

#' The Stan code `brms` writes for the root curve's predictor
#'
#' `brms` computes the `lroot` predictor for every row in its model block,
#' where the likelihood cannot read it under `reduce_sum`. The statements
#' that build it are taken from that block and run again on the rows that
#' hold the days of the window, `edt_rows`. They are the predictor's
#' declaration and its terms, the terms added row by row, and the Gaussian
#' process predictions they use. Each data object with a row per row of the
#' data is indexed by `edt_rows`, so the statements cost a row per day of
#' each curve rather than a row per row of the data. Any other statement
#' about the predictor stops with an error, so a form of `brms` code that
#' epidisttree does not know is never run wrongly.
#' @param code The model's Stan code, from [brms::make_stancode()] without
#'   threading.
#' @return Lines of Stan code that set `edt_lroot`, the predictor on the rows
#'   `edt_rows`, of which there are `edt_NW`.
#' @keywords internal
.edt_lroot_code <- function(code) {
  code_lines <- strsplit(code, "\n", fixed = TRUE)[[1]]
  first <- grep("^model \\{", code_lines)
  last <- c(
    grep("^generated quantities \\{", code_lines), length(code_lines) + 1L
  )
  stmts <- trimws(code_lines[seq(first, last[last > first][1] - 1L)])
  gp <- grepl("^vector\\[[^]]+\\] (rgp|gp_pred)_lroot_[0-9]+ =", stmts)
  decl <- stmts == "vector[N] lroot = rep_vector(0.0, N);"
  add <- startsWith(stmts, "lroot += ")
  by_row <- startsWith(stmts, "lroot[n] += ")
  used <- gp | decl | add | by_row
  other <- grepl("\\blroot\\b|_lroot_", stmts, perl = TRUE) & !used &
    !grepl("_lp[dm]f\\(", stmts) & !startsWith(stmts, "//")
  if (!any(decl) || any(other)) {
    .edt_lroot_abort(c(i = "Its Stan code is {.code {stmts[other][1]}}."))
  }
  # Data with a row per row of the data, as brms declares it.
  by_n <- regmatches(code_lines, regexec(
    "^\\s*(matrix\\[N,|vector\\[N\\]|array\\[N\\])[^;]*\\s(\\w+);", code_lines
  ))
  by_n <- unique(vapply(Filter(length, by_n), `[`, character(1), 3L))
  sub_rows <- function(x, pattern, replacement) {
    for (name in by_n) {
      x <- gsub(
        sprintf(pattern, name), sprintf(replacement, name), x,
        perl = TRUE
      )
    }
    return(x)
  }
  whole <- sub_rows(stmts[add], "\\b%s\\b(?!\\[)", "%s[edt_rows]")
  rowwise <- sub_rows(stmts[by_row], "\\b%s\\[n\\]", "%s[edt_rows[n]]")
  # A row-sized object indexed in any other way would not be on the window
  # rows.
  left <- vapply(by_n, function(name) {
    in_whole <- grepl(
      sprintf("\\b%s\\[(?!edt_rows\\])", name), whole,
      perl = TRUE
    )
    in_rows <- grepl(
      sprintf("\\b%s\\b(?!\\[edt_rows\\[n\\]\\])", name), rowwise,
      perl = TRUE
    )
    return(any(in_whole) || any(in_rows))
  }, logical(1))
  if (any(left)) {
    .edt_lroot_abort(c(
      i = "It indexes {.code {by_n[left][1]}} in a way epidisttree does not
           know."
    ))
  }
  out <- c(
    stmts[gp], "vector[edt_NW] lroot = rep_vector(0.0, edt_NW);", whole,
    if (any(by_row)) {
      c("for (n in 1:edt_NW) {", paste0("  ", rowwise), "}")
    }
  )
  out <- gsub("\\blroot\\b", "edt_lroot", out, perl = TRUE)
  # nolint next: nonportable_path_linter.
  out <- gsub("\\b(rgp|gp_pred)_lroot_", "edt_\\1_lroot_", out, perl = TRUE)
  return(out)
}

#' The `brms` version the root curve's code is read from in the tests
#' @return A version string.
#' @keywords internal
.edt_brms_tested <- function() {
  return("2.23.0")
}

#' Stop when the root curve's `brms` code is not in a known form
#'
#' The curve's predictor is read from the Stan code `brms` writes (see
#' [.edt_lroot_code()]), so a `brms` release that writes it another way
#' stops here, naming the version, rather than giving a wrong curve.
#' @param detail Named lines for [cli::cli_abort()] on what was found.
#' @param envir The environment `detail` is evaluated in.
#' @keywords internal
.edt_lroot_abort <- function(detail, envir = parent.frame()) {
  versions <- sprintf(
    "tested with {.pkg brms} %s. This is {.pkg brms} %s.",
    .edt_brms_tested(), as.character(utils::packageVersion("brms"))
  )
  cli_abort(c(
    "The root curve's {.code lroot} formula has a term epidisttree cannot
     evaluate on the days of the root window.",
    detail,
    "*" = paste(
      "epidisttree reads the curve from the Stan code {.pkg brms} writes,",
      versions
    ),
    ">" = "Please report this, with the formula, at
           {.url https://github.com/epinowcast/epidisttree/issues}."
  ), call = NULL, .envir = envir)
  return(invisible(NULL))
}

#' An integer array `stanvar` that `reduce_sum` threading can pass on
#'
#' `brms` infers a stanvar's Stan type from its R storage mode and length, so
#' it declares a multi-dimensional integer array as a flat one and passes it
#' to `partial_log_lik_lpmf` as the wrong type. The declaration is written
#' with the dimensions' names, so Stan checks the data against the scalars and
#' the code does not depend on the data's size. The `pll_args` type comes from
#' the number of dimensions.
#' @param x The data, as integers.
#' @param name The Stan name.
#' @param dims The Stan dimensions, for example `"edt_G, edt_E"`.
#' @param sizes A list of the values the names in `dims` take.
#'   Each dimension of `x` must equal its size.
#' @return A `stanvars` object.
#' @keywords internal
.edt_int_array_stanvar <- function(x, name, dims, sizes = list()) {
  # rstan reads a vector of length one as a scalar unless it has a dim.
  if (is.null(dim(x))) {
    x <- as.array(x)
  }
  if (any(x != round(x))) {
    cli_abort("{.arg {name}} must hold whole numbers.", call = NULL)
  }
  storage.mode(x) <- "integer"
  parts <- trimws(strsplit(dims, ",", fixed = TRUE)[[1]])
  expected <- vapply(
    parts, function(d) eval(parse(text = d), sizes), numeric(1)
  )
  if (!identical(unname(as.integer(expected)), as.integer(dim(x)))) {
    cli_abort(c(
      "{.arg {name}} has dimensions {dim(x)}, not {.code {dims}}.",
      i = "{.code {dims}} is {unname(expected)}."
    ), call = NULL)
  }
  return(brms::stanvar(
    x = x, name = name,
    scode = sprintf("array[%s] int %s;", dims, name),
    pll_args = sprintf(
      "data array[%s] int %s", strrep(",", length(parts) - 1L), name
    )
  ))
}

#' The `primarycensored` Stan functions
#'
#' The `primarycensored` Stan functions the likelihood calls, loaded as Stan
#' code (`cpp = FALSE`) so either `brms` backend compiles them.
#' Finding the functions it depends on takes seconds, and the code does
#' not change within a session, so it is read once and kept.
#' @return Stan code as a string.
#' @keywords internal
.edt_pcd_stan_functions <- function() {
  if (is.null(.edt_pcd_store$code)) {
    .edt_pcd_store$code <- primarycensored::pcd_load_stan_functions(
      "primarycensored_sone_pmf_vectorized",
      dependencies = TRUE, cpp = FALSE
    )
  }
  return(.edt_pcd_store$code)
}

# The code of .edt_pcd_stan_functions(), once it is read.
.edt_pcd_store <- new.env(parent = emptyenv())

#' The generic `epidisttree` Stan functions
#'
#' Prefixed by [.edt_stan_sentinels()], which the Stan files call. The
#' functions that share messages across rows of a pattern are in their own
#' file.
#' @return Stan code as a string.
#' @keywords internal
.edt_stan_functions <- function() {
  return(paste(
    c(
      .edt_stan_sentinels(), .edt_stan_chunk("epidisttree_functions.stan"),
      .edt_stan_chunk("epidisttree_shared.stan")
    ),
    collapse = "\n"
  ))
}

#' Read a Stan chunk of the package
#'
#' As epidist's `.stan_chunk()`, for the files in `inst/stan`.
#' @param path Path of the file within `inst/stan`.
#' @return Stan code as a string.
#' @keywords internal
.edt_stan_chunk <- function(path) {
  local_path <- system.file("stan", path, package = "epidisttree")
  return(paste(readLines(local_path), collapse = "\n"))
}

#' Label the Stan code with the `epidisttree` version
#'
#' As epidist's `.version_stanvar()`.
#' @return A `stanvars` object with a comment in the functions block.
#' @keywords internal
.edt_version_stanvar <- function() {
  return(brms::stanvar(
    block = "functions",
    scode = paste0(
      "// code chunks used from epidisttree ",
      utils::packageVersion("epidisttree"), "\n"
    )
  ))
}

#' Stan functions returning the sentinel values
#'
#' The sentinels are defined once, in R, as `.edt_inf_time` and
#' `.edt_missing_date`.
#' @return Stan code as a character vector.
#' @keywords internal
.edt_stan_sentinels <- function() {
  return(c(
    "/**",
    "  * Observation time that stands for none",
    "  * @ingroup epidisttree",
    "  */",
    sprintf("int epidisttree_inf_time() {\n  return %d;\n}", .edt_inf_time),
    "/**",
    "  * Value of a missing recorded date",
    "  * @ingroup epidisttree",
    "  */",
    sprintf(
      "int epidisttree_missing_date() {\n  return %d;\n}", .edt_missing_date
    )
  ))
}

#' Stratum representative rows
#' @param data An `epidist_tree_model` after
#'   [epidist::epidist_transform_data_model()].
#' @return The first row of each stratum.
#' @keywords internal
.edt_srow <- function(data) {
  return(as.integer(attr(data, "edt_srow")))
}

#' Rows, pathways and delay pmfs of each stratum
#'
#' Rows are sorted by stratum, so the rows of a stratum with components
#' (see [.edt_components()]) are a block. The root window rows, which have
#' none, are left out.
#' @param data An `epidist_tree_model` after
#'   [epidist::epidist_transform_data_model()].
#' @param comp Output of [.edt_components()].
#' @return A list with `range`, a matrix of each stratum's first and last
#'   row (`1` and `0` for a stratum with no such rows) and its root curve
#'   (`edt_curve`, `1` without one), `paths`, a strata by pathways matrix with
#'   `1` for each pathway of a component in the stratum,
#'   and `pmf`, a strata by delays matrix numbering the distinct pmfs of
#'   each delay. Strata with the same number share that delay's pmf.
#' @keywords internal
.edt_strata <- function(data, comp = .edt_components(data)) {
  n_s <- length(.edt_srow(data))
  n_g <- nrow(attr(data, "structure")$active)
  # The first and last row of each stratum, and its root curve.
  rng <- matrix(c(1L, 0L, 1L), n_s, 3, byrow = TRUE)
  paths <- matrix(0L, n_s, n_g)
  # The row of each component.
  crow <- rep(seq_len(nrow(data)), comp$cmp[, 2])
  for (s in seq_len(n_s)) {
    i <- which(data$edt_stratum == s & comp$cmp[, 2] > 0)
    if (length(i) == 0) next
    if (any(diff(i) != 1L)) {
      cli_abort("The rows of a stratum must be contiguous.")
    }
    rng[s, ] <- c(min(i), max(i), data$edt_curve[min(i)])
    paths[s, unique(comp$crow[crow %in% i, 1])] <- 1L
  }
  return(list(range = rng, paths = paths, pmf = attr(data, "edt_spmf")))
}

#' The `epidisttree` lpmf for a given data set
#'
#' The lpmf is the Stan chunk `inst/stan/tree_lpmf.stan`, read with
#' [.edt_stan_chunk()] and its placeholders filled in for the model, as
#' epidist does for its model chunks. Its body, `tree_lpmf_impl()`,
#' is fixed. Each delay's daily pmf and CDF are built with
#' `primarycensored` once per stratum of rows sharing their distributional
#' parameters, along with the pmf and CDF of each pair of delays in sequence
#' that the closed form needs. So is the log probability of being in the
#' line list for each pathway, `epidisttree_cond_lnorm()`, which does not
#' depend on a row's dates or observation time. Every row's recorded dates
#' are passed to `epidisttree_closed_ll()` where its pathway allows, and to
#' the grid likelihood `epidisttree_grid_ll()` otherwise, less that log
#' probability, and weighted by how many individuals share them. What the
#' closed form needs from each row's dates is built once in R
#' ([.edt_row_index()]), so each row only looks it up.
#'
#' The placeholders are:
#' - `edt_delay_pmf_cases`, one case per delay in
#'   `epidisttree_delay_pmf_k()`, with its `primarycensored` parameters;
#' - `edt_delay_lpdf_cases` and `edt_delay_lcdf_cases`, one case per delay
#'   in `epidisttree_delay_lpdf_k()` and `epidisttree_delay_lcdf_k()`,
#'   with the family's own density and distribution function;
#' - `edt_dpar_cases`, one case per distributional parameter in
#'   `epidisttree_dpar()`;
#' - `edt_dpars_decl` and `edt_dpars_pack`, the distributional parameters as
#'   arguments and as the values passed on. They are passed as `brms`
#'   passes them rather than packed into one array, which would copy them
#'   on every call;
#' - `edt_dates_decl` and `edt_dates_pack`, likewise for the recorded dates;
#' - `edt_lq_decl` and `edt_lq_pass`, the root curve argument and the curve
#'   passed on, a vector of one 0 without a curve;
#' - `edt_root_prior_id`, the root prior: 0 flat, 1 growth, 2 a curve;
#' - `edt_perror_dp`, `edt_pmiss_dp` and `edt_pgrowth_dp`, the index of
#'   `perror`, `pmiss` and `pgrowth` among the distributional parameters, 0
#'   without growth;
#' - `edt_perror_off` and `edt_pmiss_off`, the index of each event's offset to
#'   `perror` and `pmiss`, 0 for an offset fixed at 0. Such an offset is
#'   never read, so the default model costs what a shared one does;
#' - `edt_mix_id`, 1 when the pathway probabilities are in the model, so
#'   each row mixes over its possible pathways, and 0 otherwise;
#' - `edt_ppath_dp`, the index of each `ppath` parameter, an empty array
#'   with one pathway;
#' - `edt_error_kind`, `edt_error_size_dp` and `edt_error_theta_dp`: each
#'   error family (1 uniform, 2 Laplace, 3 normal), and the index of its
#'   kernel parameter and mixing weight (0 for none).
#'
#' A parameter the formula fixes is passed by `brms` as one value, so it is
#' declared `real` and read without a row index.
#'
#' With `options(epidisttree.profile = TRUE)` each stage keeps its Stan
#' `profile()` statement, so its time shows in `cmdstanr`'s `$profiles()`.
#' Otherwise each is a plain block.
#' @param data An `epidist_tree_model`.
#' @param profile Whether to keep the Stan `profile()` statements.
#' @return Stan code as a string.
#' @keywords internal
.edt_stan_lpmf <- function(data,
                           profile = getOption("epidisttree.profile", FALSE)) {
  spec <- .edt_dpar_spec(data)
  n_e <- length(attr(data, "structure")$events)
  root_prior <- .edt_root_prior_id(attr(data, "primary"))
  dates <- paste0("d", seq_len(n_e))
  dp_index <- function(dpar) {
    return(match(dpar, spec$dpars))
  }
  fixed <- .edt_fixed(data)
  off_index <- function(dpars) {
    zero <- vapply(fixed[dpars], .edt_is_zero, logical(1))
    return(toString(ifelse(zero, 0L, dp_index(dpars))))
  }
  is_fixed <- spec$dpars %in% names(fixed)
  subs <- c(
    edt_delay_pmf_cases = .edt_delay_pmf_cases(data, spec),
    edt_delay_kernel_cases = .edt_delay_pmf_cases(data, spec, kernel = TRUE),
    edt_delay_lpdf_cases = .edt_delay_density_cases(data, spec, "lpdf"),
    edt_delay_lcdf_cases = .edt_delay_density_cases(data, spec, "lcdf"),
    edt_delay_logq_cases = .edt_delay_logq_cases(data, spec),
    edt_delay_exact_cases = .edt_delay_exact_cases(data),
    edt_quad_nodes = .edt_quad_stan(.edt_quad_of(data)),
    edt_dpar_cases = .edt_stan_cases("j", .edt_dpar_ref(spec$dpars, data)),
    edt_dpars_decl = toString(
      paste(ifelse(is_fixed, "real", "vector"), spec$dpars)
    ),
    edt_dpars_pack = toString(spec$dpars),
    edt_dpar_count = as.character(length(spec$dpars)),
    edt_dates_decl = toString(paste("array[] int", dates)),
    edt_dates_pack = toString(dates),
    edt_lq_decl = if (root_prior == 2L) ", matrix lq" else "",
    edt_lq_pass = if (root_prior == 2L) "lq" else "rep_matrix(0, 1, 1)",
    edt_root_prior_id = as.character(root_prior),
    edt_perror_dp = as.character(dp_index("perror")),
    edt_pmiss_dp = as.character(dp_index("pmiss")),
    edt_perror_off = off_index(spec$offsets$perror),
    edt_pmiss_off = off_index(spec$offsets$pmiss),
    edt_error_kind = toString(match(.edt_error(data), .edt_error_kinds())),
    edt_error_size_dp = toString(.edt_or_zero(dp_index(spec$error$size))),
    edt_error_theta_dp = toString(.edt_or_zero(dp_index(spec$error$theta))),
    edt_pgrowth_dp = as.character(
      if (root_prior == 1L) dp_index("pgrowth") else 0L
    ),
    edt_mix_id = as.character(as.integer(.edt_mixing(data))),
    edt_ppath_count = as.character(length(spec$ppath)),
    edt_ppath_dp = if (length(spec$ppath) > 0) {
      sprintf("{%s}", toString(dp_index(spec$ppath)))
    } else {
      "rep_array(0, 0)"
    }
  )
  latent <- inherits(data, "epidist_tree_latent_model")
  code <- paste(
    .edt_stan_chunk("tree_helpers.stan"),
    if (latent) {
      .edt_stan_chunk("tree_latent_density.stan")
    },
    if (latent) {
      .edt_stan_chunk("tree_latent_engine.stan")
    },
    .edt_stan_chunk(if (latent) "tree_latent_lpmf.stan" else "tree_lpmf.stan"),
    sep = "\n"
  )
  for (placeholder in names(subs)) {
    code <- gsub(placeholder, subs[[placeholder]], code, fixed = TRUE)
  }
  if (!isTRUE(profile)) {
    code <- gsub("profile\\(\"[a-z_]+\"\\) ", "", code)
  }
  return(code)
}

#' Distributional parameters on row `i` in Stan
#'
#' A parameter the formula fixes is one value rather than a vector.
#' @param dpars Parameter names.
#' @param data An `epidist_tree_model`. Its fixed parameters are
#'   those of [.edt_fixed()].
#' @return Stan expressions, one per parameter.
#' @keywords internal
.edt_dpar_ref <- function(dpars, data) {
  fixed <- dpars %in% names(.edt_fixed(data))
  return(ifelse(fixed, dpars, paste0(dpars, "[i]")))
}

#' Stan code of a family in terms of the model's parameters
#' @param code Stan code that uses the family's own parameter names.
#' @param fam The delay's family.
#' @param refs The Stan reference of each parameter, from [.edt_dpar_ref()].
#' @return `code` with each parameter name replaced by its reference.
#' @keywords internal
.edt_with_refs <- function(code, fam, refs) {
  for (i in seq_along(fam$dpars)) {
    code <- gsub(paste0("\\b", fam$dpars[i], "\\b"), refs[i], code)
  }
  return(code)
}

#' The root prior's code in the Stan functions
#' @param primary The `primary` of the model data.
#' @return `0` for flat, `1` for exponential growth and `2` for a root
#'   curve.
#' @keywords internal
.edt_root_prior_id <- function(primary) {
  if (identical(primary, "curve")) {
    return(2L)
  }
  return(as.integer(identical(primary, "expgrowth")))
}

#' One case per delay of `epidisttree_delay_pmf_k()`
#'
#' Each delay's `primarycensored` parameters, which may be a different
#' parameterisation from the family's own Stan density, as for the Stacy
#' form of gengamma, written in terms of the model's distributional
#' parameters on row `i`.
#' @param data An `epidist_tree_model`.
#' @param spec The model's parameters from [.edt_dpar_spec()].
#' @return Stan code as a string.
#' @keywords internal
.edt_delay_pmf_cases <- function(data, spec, kernel = FALSE) {
  delays <- attr(data, "delays")
  primary <- epidist::epidist_primary_stancode(
    .edt_primary_name(data),
    index = "i"
  )
  pmfs <- vapply(seq_len(nrow(delays)), function(k) {
    fam <- delays$family[[k]]
    refs <- .edt_dpar_ref(spec$delay[[k]], data)
    native <- .edt_with_refs(fam$pcd_param %||% fam$param, fam, refs)
    if (kernel) {
      return(sprintf(
        "epidisttree_node_kernel(D, %d, {%s}, %s, from, u, glw, to_nodes)",
        fam$pcd_id, native, primary
      ))
    }
    return(sprintf(
      "epidisttree_delay_pmf(D, %d, {%s}, %s)", fam$pcd_id, native, primary
    ))
  }, character(1))
  return(.edt_stan_cases("k", pmfs))
}

#' One case per delay of the family's density or distribution function
#'
#' The delay's own Stan density or distribution function, in the family's
#' parameterisation, written in terms of the model's distributional
#' parameters on row `i`. The cases return the log density, or the
#' log distribution function.
#' @param data An `epidist_tree_model`.
#' @param spec The model's parameters from [.edt_dpar_spec()].
#' @param what `"lpdf"` or `"lcdf"`.
#' @return Stan code as a string.
#' @keywords internal
.edt_delay_density_cases <- function(data, spec, what) {
  delays <- attr(data, "delays")
  cases <- vapply(seq_len(nrow(delays)), function(k) {
    fam <- delays$family[[k]]
    refs <- .edt_dpar_ref(spec$delay[[k]], data)
    if (identical(.edt_family_name(fam), "gengamma")) {
      return(.edt_gengamma_case(what, fam, refs))
    }
    return(sprintf(
      "%s_%s(x | %s)", fam$family, what, .edt_with_refs(fam$param, fam, refs)
    ))
  }, character(1))
  return(.edt_stan_cases("k", cases))
}

#' Stan code of the density or distribution function of a gengamma delay
#'
#' Both are in the Stacy form that `primarycensored` takes, with the
#' `pcd_param` of the family written in terms of the model's parameters on
#' row `i`. The distribution function is `primarycensored`'s.
#' @param what `"lpdf"` or `"lcdf"`.
#' @param fam The delay's family.
#' @param refs The Stan references of the delay's parameters on row `i`.
#' @return Stan code as a string.
#' @keywords internal
.edt_gengamma_case <- function(what, fam, refs) {
  native <- .edt_with_refs(fam$pcd_param, fam, refs)
  if (what == "lpdf") {
    return(sprintf("epidisttree_gengamma_logdens(x, %s)", native))
  }
  return(sprintf("gengamma_lcdf(x | %s)", native))
}

#' The family's closed form quantile or starting point for it
#'
#' One case per delay of the log of its lag at a probability `P`, with
#' `lP = log(P)`. A lognormal and a Weibull delay have a closed form. A gamma
#' delay has the Wilson-Hilferty approximation, from which the search in
#' `epidisttree_latent_quantile()` converges in about two steps. Any other
#' family starts the search at a lag of one day.
#' @param data An `epidist_tree_model`.
#' @param spec The model's parameters from [.edt_dpar_spec()].
#' @return Stan code as a string.
#' @keywords internal
.edt_delay_logq_cases <- function(data, spec) {
  delays <- attr(data, "delays")
  cases <- vapply(seq_len(nrow(delays)), function(k) {
    fam <- delays$family[[k]]
    refs <- .edt_dpar_ref(spec$delay[[k]], data)
    pars <- strsplit(fam$param, ", ", fixed = TRUE)[[1]]
    pars <- paste0("(", .edt_with_refs(pars, fam, refs), ")")
    z <- "inv_Phi(fmin(fmax(exp(lP), 1e-12), 1 - 1e-12))"
    return(switch(.edt_family_name(fam),
      lognormal = sprintf("%s + %s * %s", pars[1], pars[2], z),
      weibull = sprintf(
        "log(%s) + log(-log1m_exp(lP)) * inv(%s)", pars[2], pars[1]
      ),
      gamma = sprintf(
        paste0(
          "log(%1$s / %2$s) + 3 * log(fmax(1e-2, 1 - 1 / (9 * %1$s) + ",
          "%3$s / (3 * sqrt(%1$s))))"
        ),
        pars[1], pars[2], z
      ),
      gengamma = sprintf(
        paste0(
          "%1$s + 3 * %2$s * log(fmax(1e-2, 1 - square(%3$s) / 9 + ",
          "%3$s * %4$s / 3)) / %3$s"
        ),
        pars[1], pars[2], pars[3], z
      ),
      "0"
    ))
  }, character(1))
  return(.edt_stan_cases("k", cases))
}

#' Whether each delay's log lag at a probability is exact
#'
#' The cases of `epidisttree_delay_logq_exact_k()`, 1 for the families whose
#' case in [.edt_delay_logq_cases()] is the quantile.
#' @inheritParams .edt_delay_logq_cases
#' @return Stan code as a string.
#' @keywords internal
.edt_delay_exact_cases <- function(data) {
  delays <- attr(data, "delays")
  exact <- vapply(seq_len(nrow(delays)), function(k) {
    name <- .edt_family_name(delays$family[[k]])
    return(as.character(as.integer(name %in% c("lognormal", "weibull"))))
  }, character(1))
  return(.edt_stan_cases("k", exact))
}

#' Stan code returning one of several values by an index
#'
#' @param index Name of the index.
#' @param values Stan expressions, one for each value of the index from 1.
#' @return Stan code as a string: one `if` per value but the last, which is
#'   returned otherwise.
#' @keywords internal
.edt_stan_cases <- function(index, values) {
  n <- length(values)
  cases <- sprintf(
    "  if (%s == %d) {\n    return %s;\n  }", index, seq_len(n), values
  )
  cases[n] <- sprintf("  return %s;", values[n])
  return(paste(cases, collapse = "\n"))
}

#' Rows that hold the days of the root window
#'
#' One block of rows per root curve (`edt_curve`), each with one row per day
#' of the root window, `root_day` from `0` and a weight `n` of zero, so they
#' add nothing to the likelihood. `brms` evaluates the curve `lroot` on
#' these rows. Every other column is copied from the first row of the
#' curve, so the rows fall in its stratum and pathway and carry the values
#' the curve's formula reads.
#' @param data Rows of an `epidist_tree_model`, with `edt_curve`.
#' @param W Number of days in the root window.
#' @return A data frame with `W` rows per curve and the columns of `data`.
#' @keywords internal
.edt_window_rows <- function(data, W) {
  curves <- sort(unique(data$edt_curve))
  first <- match(curves, data$edt_curve)
  out <- data[rep(first, each = W), , drop = FALSE]
  out$root_day <- rep(seq_len(W) - 1L, length(curves))
  out$n <- 0
  # A row stands for its day, so the window starts `root_day` days before it.
  out$edt_tref <- -out$root_day
  if (!is.null(out[["edt_unit"]])) out$edt_unit <- 0L
  rownames(out) <- NULL
  return(out)
}

#' Variables the root curve's formula reads other than the day
#'
#' @param formula The model formula.
#' @param data The rows the variables are looked up in.
#' @return The names of the columns of `data` that the `lroot` formula
#'   reads, other than `root_day`.
#' @keywords internal
.edt_curve_vars <- function(formula, data) {
  f <- formula$pforms$lroot
  if (is.null(f)) {
    return(character(0))
  }
  vars <- setdiff(all.vars(f), c("lroot", "root_day"))
  return(intersect(vars, names(data)))
}

#' The root curve of each row
#'
#' Rows that share the values the curve's formula reads, other than the
#' day, share one curve over the root window.
#' @param data Rows of an `epidist_tree_model`.
#' @param vars Output of [.edt_curve_vars()].
#' @return An integer vector numbering each row's curve from 1.
#' @keywords internal
.edt_curve_groups <- function(data, vars) {
  if (length(vars) == 0) {
    return(rep(1L, nrow(data)))
  }
  key <- .edt_key(vars, data)
  return(match(key, unique(key)))
}
