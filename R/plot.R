#' Plot posterior delay draws
#'
#' `plot()` and `autoplot()` methods for the draws from
#' [epidisttree_delay_parameter_draws()] or
#' [epidisttree_delay_summary_draws()]. Each delay and pathway gets its own
#' panel, drawn by `epidist`'s
#' [plot()][epidist::plot.epidist_delay_draws] method for delay draws in the
#' delay's family, so the plots have the same style and arguments as other
#' `epidist` models.
#'
#' `type = "parameters"`, the default, draws the posterior density of each
#' delay's distributional parameters, mean and standard deviation.
#' `type = "delay"` draws each delay's continuous density, before daily
#' censoring.
#'
#' @param x,object Output of [epidisttree_delay_summary_draws()] or
#'   [epidisttree_delay_parameter_draws()].
#' @param type `"parameters"` or `"delay"`, as in `epidist`.
#' @param by Optional columns of the draws to colour by. Defaults to `.row`
#'   when the draws have more than one row of `newdata`.
#' @param true_values Optional data frame with columns `delay`, `mean` and
#'   `sd`, such as the `true_delays` of [simulate_epidisttree()]. They are
#'   drawn as dashed lines in the panels of the delays they give, one for each
#'   row that matches the covariates of the draws. When several
#'   delays run between the same events, a `delay_pathways` column says which
#'   one each row is for. `epidist`'s plot
#'   takes a named vector of parameters for its one delay, while this takes
#'   one row per delay.
#' @param ... Passed to `epidist`'s method, for example `ndraws`, `probs`
#'   and `max_delay`.
#' @return A `ggplot` object.
#' @family plot
#' @examplesIf interactive() && requireNamespace("ggplot2", quietly = TRUE)
#' # Fitting compiles a Stan model, so this only runs interactively.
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
#' draws <- epidisttree_delay_summary_draws(fit)
#' plot(draws)
#' plot(draws, type = "delay")
#' @method plot epidisttree_delay_draws
#' @export
plot.epidisttree_delay_draws <- function(x, ...) {
  .edt_check_ggplot2()
  return(ggplot2::autoplot(x, ...))
}

#' @rdname plot.epidisttree_delay_draws
#' @exportS3Method ggplot2::autoplot
autoplot.epidisttree_delay_draws <- function(object,
                                             type = c("parameters", "delay"),
                                             by = NULL, true_values = NULL,
                                             ...) {
  .edt_check_ggplot2()
  type <- match.arg(type)
  assert_data_frame(object)
  assert_names(
    names(object),
    must.include = c(".draw", "delay", "family", "mu")
  )
  if (!is.null(true_values)) {
    assert_data_frame(true_values)
    assert_names(
      names(true_values),
      must.include = c("delay", "mean", "sd")
    )
  }
  draws <- as.data.frame(object)
  # Every panel must have the same layers, so its data can be stacked under
  # the first panel's layers. The layers depend on `type`, `...` and `by`,
  # so `by` is set once for all panels, as `epidist` would set it.
  if (is.null(by) && length(unique(draws$.row)) > 1) by <- ".row"
  label <- .edt_delay_label(draws)
  facet <- factor(label, levels = unique(label))
  panels <- lapply(levels(facet), function(lab) {
    d <- draws[facet == lab, , drop = FALSE]
    p <- ggplot2::autoplot(
      .edt_as_delay_draws(d, by),
      type = type, by = by, ...
    )
    p$data$.facet <- factor(lab, levels = levels(facet))
    truth <- .edt_panel_truth(
      .edt_covariate_truth(
        .edt_pathway_truth(true_values, d, draws), d,
        c("delay_pathways", "mean", "sd", .edt_family(d$family[1])$dpars)
      ), d$delay[1], d$family[1],
      type, p
    )
    return(list(plot = p, truth = truth))
  })
  p <- panels[[1]]$plot
  p$data <- do.call(rbind, lapply(panels, function(x) {
    return(x$plot$data)
  }))
  truth <- do.call(rbind, lapply(panels, function(x) {
    return(x$truth)
  }))
  if (identical(type, "parameters")) {
    if (!is.null(truth)) {
      p <- p + ggplot2::geom_vline(
        data = truth, ggplot2::aes(xintercept = .data$value),
        linetype = "dashed", colour = "grey30"
      )
    }
    return(p + ggplot2::facet_wrap(
      ggplot2::vars(.data$.facet, .data$parameter),
      scales = "free", labeller = ggplot2::label_wrap_gen(width = 25)
    ))
  }
  if (!is.null(truth)) {
    p <- p + ggplot2::geom_line(
      data = truth, ggplot2::aes(
        x = .data$delay, y = .data$density, group = .data$truth
      ),
      linetype = "dashed", colour = "grey30", inherit.aes = FALSE
    )
  }
  return(
    p +
      ggplot2::facet_wrap(
        ggplot2::vars(.data$.facet),
        scales = "free", labeller = ggplot2::label_wrap_gen(width = 25)
      ) +
      ggplot2::labs(x = "Delay (days)")
  )
}

#' Plot the error and missingness probabilities
#'
#' Shows the posterior median and credible intervals of the probability
#' that a recorded date is wrong and that a date is
#' missing, with [ggdist::stat_pointinterval()]. With an error kernel or
#' mixture it also shows the weight of each error family, as a
#' probability, and the kernel's scale in days in a panel of its own.
#' The missingness probability is left out when it is not estimated, as when
#' no row is censored.
#'
#' @param draws Output of [epidisttree_prob_draws()].
#' @param true_values Optional true values, drawn as hollow points. Either a
#'   data frame with a row per `event` and the columns of `draws`, such as the
#'   `true_probs` of [simulate_epidisttree()], or a named numeric vector, such
#'   as `c(perror = 0.05, pmiss = 0.2)`. In a vector, name a value for one
#'   event as, for example, `"pmiss:onset"`. Error-family parameters take
#'   their column names, such as `errorscale`.
#' @param .width Widths of the credible intervals, as in `ggdist`.
#' @return A `ggplot` object.
#' @family plot
#' @examplesIf interactive() && requireNamespace("ggplot2", quietly = TRUE)
#' # Fitting compiles a Stan model, so this only runs interactively.
#' delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
#' sim <- simulate_epidisttree(
#'   100, delays,
#'   mean = c(3, 5), sd = c(2, 3),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
#'   obs_date = as.Date("2025-03-01")
#' )
#' data <- as_epidist_tree_model(
#'   sim$observed, delays,
#'   obs_date = as.Date("2025-03-01"), date_min = as.Date("2025-01-01")
#' )
#' fit <- epidist::epidist(
#'   data,
#'   formula = mu ~ 1, family = brms::lognormal(),
#'   chains = 2, cores = 2, refresh = 0
#' )
#' plot_epidisttree_probs(epidisttree_prob_draws(fit))
#' @export
plot_epidisttree_probs <- function(draws, true_values = NULL,
                                   .width = c(0.5, 0.9)) {
  .edt_check_ggplot2()
  if (!requireNamespace("ggdist", quietly = TRUE)) {
    cli_abort(c(
      "The {.pkg ggdist} package is needed to plot probabilities.",
      i = "Install it with {.code install.packages(\"ggdist\")}."
    ))
  }
  assert_data_frame(draws)
  assert_numeric(.width, lower = 0, upper = 1, min.len = 1)
  if (is.data.frame(true_values)) {
    assert_names(names(true_values), must.include = "event")
  } else {
    assert_numeric(true_values, names = "unique", null.ok = TRUE)
  }
  cols <- intersect(c("perror", "pmiss"), names(draws))
  err_cols <- c(
    intersect(.edt_kernel_sizes(), names(draws)),
    grep("^errortheta", names(draws), value = TRUE)
  )
  if (length(cols) == 0) {
    cli_abort(c(
      "{.arg draws} has no error or missingness probabilities.",
      i = "Use the output of {.fn epidisttree_prob_draws}."
    ))
  }
  long <- .edt_prob_long(draws, c(cols, err_cols))
  one_row <- nlevels(long$.row) == 1
  p <- ggplot2::ggplot(
    long, ggplot2::aes(x = .data$.value, y = .data$.variable)
  )
  if (one_row) {
    p <- p + ggdist::stat_pointinterval(
      .width = .width, colour = epidist::epidist_palette()[5]
    )
  } else {
    p <- p +
      ggdist::stat_pointinterval(
        ggplot2::aes(colour = .data$.row),
        .width = .width, position = ggplot2::position_dodge(width = 0.5)
      ) +
      epidist::scale_colour_epidist() +
      ggplot2::labs(colour = "Row")
  }
  if (!is.null(true_values)) {
    if (is.data.frame(true_values)) {
      true_values <- .edt_prob_truth(
        .edt_covariate_truth(true_values, draws, c(cols, err_cols)),
        c(cols, err_cols), levels(long$.variable)
      )
    }
    # A shared true value is drawn on every event of that probability.
    lab <- .edt_prob_label(names(true_values))
    tr <- do.call(rbind, Map(function(l, v) {
      at <- levels(long$.variable)
      at <- at[at == l | startsWith(at, paste0(l, " ("))]
      return(data.frame(.variable = at, .value = rep(v, length(at))))
    }, lab, unname(true_values)))
    tr$.variable <- factor(tr$.variable, levels = levels(long$.variable))
    tr$.panel <- .edt_prob_panel(as.character(tr$.variable))
    p <- p + ggplot2::geom_point(
      data = tr, shape = 21, fill = "white", colour = "black", size = 3,
      stroke = 1
    )
  }
  x_lab <- "Probability"
  if (nlevels(factor(long$.panel)) > 1) {
    # Kernel scales are in days, so they get a panel and an axis of their
    # own.
    p <- p + ggplot2::facet_wrap(
      ggplot2::vars(.data$.panel),
      ncol = 1, scales = "free"
    )
    x_lab <- NULL
  }
  p <- p +
    ggplot2::labs(x = x_lab, y = NULL) +
    epidist::theme_epidist()
  return(p)
}

#' Plot the recorded dates of each individual
#'
#' The `epidisttree` version of [epidist::plot_events()], for a line list with
#' several events. Draws one row per individual, ordered by their earliest
#' recorded date, with a point for each recorded date coloured by event and
#' a line from the earliest to the latest. Missing dates are not drawn. A
#' dashed vertical line marks the observation date when one is given, or a
#' short line on each row when it differs between individuals.
#'
#' When there are more than `n` individuals, `n` evenly spaced individuals
#' in that order are drawn, which keeps the shape of the outbreak without
#' over-plotting. The column named by `by` is kept in the plot data, so the
#' plot can be faceted by it.
#'
#' @param data An `epidist_tree_model` from
#'   [as_epidist_tree_model()].
#' @param obs_date The date the line list was extracted, to mark in the
#'   plot, or the name of a column of `data` with a date for each individual.
#'   `NULL`, the default, and `Inf` draw no line.
#' @param by A string naming a column of `data` to colour the individuals
#'   by. Events then have their own shapes. If `NULL`, the default, events
#'   are coloured.
#' @param n The maximum number of individuals to draw. Defaults to 200. Use
#'   `Inf` to draw every individual.
#' @return A `ggplot` object.
#' @family plot
#' @export
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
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
#' plot_epidisttree_events(data, n = 50)
plot_epidisttree_events <- function(data, obs_date = NULL, by = NULL,
                                    n = 200) {
  .edt_check_ggplot2()
  if (!is_epidist_tree_model(data)) {
    cli_abort(
      "{.arg data} must be an {.cls epidist_tree_model} object."
    )
  }
  assert_string(by, null.ok = TRUE)
  assert_number(n, lower = 1)
  if (!is.null(by)) assert_names(names(data), must.include = by)
  obs <- .edt_obs_days(obs_date %||% Inf, data)
  events <- attr(data, "structure")$events
  dates <- .edt_recorded_dates(data, events)
  recorded <- which(rowSums(!is.na(dates)) > 0)
  if (length(recorded) < nrow(dates)) {
    cli_inform(
      "Leaving out {nrow(dates) - length(recorded)} row{?s} with no recorded
      dates."
    )
  }
  first <- apply(dates[recorded, , drop = FALSE], 1, min, na.rm = TRUE)
  ord <- recorded[order(first)]
  keep <- ord
  if (length(ord) > n) keep <- ord[round(seq(1, length(ord), length.out = n))]
  case <- match(keep, ord)
  long <- do.call(rbind, lapply(seq_along(events), function(k) {
    out <- data.frame(
      case = case,
      event = events[k],
      date = as.Date(dates[keep, k], origin = "1970-01-01"),
      stringsAsFactors = FALSE
    )
    if (!is.null(by)) out[[by]] <- factor(data[[by]][keep])
    return(out)
  }))
  long <- long[!is.na(long$date), , drop = FALSE]
  long$event <- factor(long$event, levels = events)
  spans <- do.call(rbind, lapply(split(long, long$case), function(d) {
    out <- data.frame(case = d$case[1], from = min(d$date), to = max(d$date))
    if (!is.null(by)) out[[by]] <- d[[by]][1]
    return(out)
  }))
  p <- ggplot2::ggplot(long, ggplot2::aes(y = .data$case)) +
    ggplot2::geom_segment(
      data = spans,
      ggplot2::aes(x = .data$from, xend = .data$to, yend = .data$case),
      colour = "grey70", linewidth = 0.4
    )
  if (is.null(by)) {
    p <- p +
      ggplot2::geom_point(
        ggplot2::aes(x = .data$date, colour = .data$event),
        size = 1.2
      ) +
      epidist::scale_colour_epidist() +
      ggplot2::labs(colour = "Event")
  } else {
    p <- p +
      ggplot2::geom_point(
        ggplot2::aes(
          x = .data$date, colour = .data[[by]], shape = .data$event
        ),
        size = 1.2
      ) +
      epidist::scale_colour_epidist() +
      ggplot2::labs(colour = by, shape = "Event")
  }
  # One date for everyone has no position of its own.
  marks <- if (is.character(obs_date) && obs_date %in% names(data)) {
    .edt_obs_marks(obs[keep], case)
  } else {
    .edt_obs_marks(obs)
  }
  return(p + marks +
    ggplot2::labs(x = "Date", y = "Individual") +
    epidist::theme_epidist())
}

#' Mark observation dates in a plot with a row for each individual
#' @param obs Observation dates as days since the epoch, `Inf` for none.
#' @param y The position of the individual of each date, or `NULL` for one
#'   date shared by everyone.
#' @return A layer, or `NULL` without a date.
#' @keywords internal
.edt_obs_marks <- function(obs, y = NULL) {
  dated <- is.finite(obs)
  if (!any(dated)) {
    return(NULL)
  }
  if (is.null(y)) {
    return(ggplot2::geom_vline(
      xintercept = as.Date(obs), linetype = "dashed", colour = "grey30"
    ))
  }
  marks <- data.frame(.obs = as.Date(obs), .y = y)[dated, ]
  return(ggplot2::geom_point(
    data = marks, ggplot2::aes(x = .data$.obs, y = .data$.y),
    shape = "|", size = 4, colour = "grey30", inherit.aes = FALSE
  ))
}

#' Recorded dates of each row of the model data
#' @param data An `epidist_tree_model`.
#' @param events Event names, in the order of the `edt_d` columns.
#' @return A numeric matrix of dates (days since 1970-01-01), rows by
#'   events, `NA` where unrecorded.
#' @keywords internal
.edt_recorded_dates <- function(data, events) {
  rel <- .edt_model_dates(data)
  rel[!.edt_is_recorded(rel)] <- NA
  out <- as.numeric(.edt_row_anchor(data)) + rel
  colnames(out) <- events
  return(out)
}

#' Plot corrected dates against recorded dates
#'
#' A timeline of the corrected line list, with one row per individual and
#' points coloured by event. The shape of a point is the `status` that
#' [epidisttree_summarise_dates()] gives the date.
#'
#' Correct dates are filled circles and possible errors are open circles, both
#' at the recorded date. A likely or highly likely error is a grey cross at
#' its recorded date, with an arrow to a diamond at the posterior median of its
#' true date. The diamond is open for a likely error and filled for a highly
#' likely one. Imputed dates are filled triangles at their posterior median.
#' Medians have thin 95% intervals. Events that have probably not happened yet
#' are open triangles at the observation date, when it is given.
#'
#' @param draws Output of [epidisttree_date_draws()]. The plot summarises
#'   them with [epidisttree_summarise_dates()].
#' @param ids Individuals to show. Defaults to those with a likely or highly
#'   likely error.
#' @param n Maximum number of individuals to show.
#' @param obs_date The date the line list was extracted, drawn as a dashed
#'   line, or the name of a column of `draws` with a date for each person,
#'   drawn as a short line on each row. An unrecorded event with a true date
#'   after it has not happened yet. `NULL`, the default, and `Inf` set no
#'   date.
#' @param thresholds Three increasing probabilities of error, at or above
#'   which a recorded date is a possible, a likely and a highly likely error,
#'   as in [epidisttree_summarise_dates()]. A date at or above the second is
#'   drawn at its posterior median.
#' @return A `ggplot` object.
#' @family plot
#' @examplesIf interactive() && requireNamespace("ggplot2", quietly = TRUE)
#' # Fitting compiles a Stan model, so this only runs interactively.
#' delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
#' sim <- simulate_epidisttree(
#'   100, delays,
#'   mean = c(3, 5), sd = c(2, 3),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
#'   obs_date = as.Date("2025-03-01")
#' )
#' data <- as_epidist_tree_model(
#'   sim$observed, delays,
#'   obs_date = as.Date("2025-03-01"), date_min = as.Date("2025-01-01")
#' )
#' fit <- epidist::epidist(
#'   data,
#'   formula = mu ~ 1, family = brms::lognormal(),
#'   chains = 2, cores = 2, refresh = 0
#' )
#' plot_epidisttree_dates(
#'   epidisttree_date_draws(fit, data, ndraws = 100),
#'   obs_date = as.Date("2025-03-01")
#' )
#' @export
plot_epidisttree_dates <- function(draws, ids = NULL, n = 30,
                                   obs_date = NULL,
                                   thresholds = c(0.05, 0.5, 0.95)) {
  .edt_check_ggplot2()
  assert_count(n, positive = TRUE)
  dates <- epidisttree_summarise_dates(
    draws, obs_date,
    thresholds = thresholds
  )
  likely <- c("Likely error", "Highly likely error")
  if (is.null(ids)) {
    ids <- unique(dates$id[dates$status %in% likely])
    if (length(ids) == 0) {
      cli_inform("No likely errors, so showing every individual.")
      ids <- unique(dates$id)
    }
  }
  ids <- utils::head(unique(ids), n)
  d <- dates[dates$id %in% ids, , drop = FALSE]
  d$event <- factor(d$event, levels = unique(dates$event))
  d$shown <- d$median
  kept <- d$status %in% c("Correct", "Possible error")
  d$shown[kept] <- d$recorded[kept]
  obs <- .edt_summary_obs(draws, obs_date)
  own_obs <- is.character(obs_date) && obs_date %in% names(draws)
  if (own_obs) obs <- obs[match(d$.row, draws$.row)]
  late <- d$status == "Not yet happened"
  at_obs <- as.Date(ifelse(is.infinite(obs), NA_real_, obs))
  d$shown[late] <- if (own_obs) at_obs[late] else at_obs
  first <- tapply(as.numeric(d$shown), d$id, min, na.rm = TRUE)
  d$id <- factor(d$id, levels = names(sort(first, decreasing = TRUE)))
  d$status <- factor(d$status, levels = names(.edt_status_shapes()))
  medians <- d[d$status %in% c(likely, "Imputed missing"), , drop = FALSE]
  wrong <- medians[!is.na(medians$recorded), , drop = FALSE]
  # Likely errors are larger, so they go under other dates on the same day.
  drawn <- d[order(!d$status %in% likely), , drop = FALSE]
  p <- ggplot2::ggplot(d, ggplot2::aes(y = .data$id, colour = .data$event)) +
    ggplot2::geom_linerange(
      data = medians, ggplot2::aes(xmin = .data$q2.5, xmax = .data$q97.5),
      linewidth = 0.3, na.rm = TRUE
    ) +
    ggplot2::geom_segment(
      data = wrong, ggplot2::aes(x = .data$recorded, xend = .data$median),
      colour = "grey50", linewidth = 0.3,
      arrow = ggplot2::arrow(length = ggplot2::unit(0.12, "cm"))
    ) +
    ggplot2::geom_point(
      data = wrong, ggplot2::aes(x = .data$recorded),
      colour = "grey50", shape = 4, size = 1.5
    ) +
    ggplot2::geom_point(
      data = drawn, ggplot2::aes(
        x = .data$shown, shape = .data$status, size = .data$status
      ),
      na.rm = TRUE
    ) +
    ggplot2::scale_shape_manual(values = .edt_status_shapes(), drop = TRUE) +
    ggplot2::scale_size_manual(values = .edt_status_sizes(), drop = TRUE) +
    epidist::scale_colour_epidist()
  p <- p + if (own_obs) {
    first_row <- !duplicated(d$.row)
    .edt_obs_marks(obs[first_row], d$id[first_row])
  } else {
    .edt_obs_marks(obs)
  }
  p <- p +
    ggplot2::labs(
      x = "Date", y = "Individual", colour = "Event", shape = NULL,
      size = NULL
    ) +
    epidist::theme_epidist()
  return(p)
}

#' Point shapes for each status of a date
#' @return A named integer vector.
#' @keywords internal
.edt_status_shapes <- function() {
  return(c(
    Correct = 16L, "Possible error" = 1L, "Likely error" = 5L,
    "Highly likely error" = 18L, "Imputed missing" = 17L,
    "Not yet happened" = 2L
  ))
}

#' Point sizes for each status of a date
#'
#' A filled diamond is drawn smaller than a circle of the same size, so
#' likely errors have a larger size.
#' @return A named numeric vector.
#' @keywords internal
.edt_status_sizes <- function() {
  return(c(
    Correct = 2, "Possible error" = 2, "Likely error" = 2.5,
    "Highly likely error" = 3.5, "Imputed missing" = 2, "Not yet happened" = 2
  ))
}

#' Delay draws of one delay as `epidist` delay draws
#'
#' Uses [epidist::add_summaries()], which records the family.
#' @param d Draws of one delay.
#' @param by Columns to keep for colouring, or `NULL`.
#' @return An `epidist_delay_draws` object.
#' @keywords internal
.edt_as_delay_draws <- function(d, by = NULL) {
  fam <- .edt_family(d$family[1])
  absent <- setdiff(fam$dpars, names(d))
  if (length(absent) > 0) {
    cli_abort(
      "{.arg draws} is missing the delay parameter{?s} {.val {absent}}."
    )
  }
  ids <- intersect(c(".row", ".chain", ".iteration", ".draw", by), names(d))
  x <- d[c(ids, fam$dpars)]
  return(epidist::add_summaries(x, family = fam))
}

#' True values of one delay's panel, as plotted
#'
#' For `type = "parameters"` these are the plotted parameters' true values,
#' and for `type = "delay"` the true density over the panel's delays.
#' @param true_values `NULL` or a data frame with columns `delay`, `mean`
#'   and `sd`.
#' @param delay Name of the delay.
#' @param family Family name.
#' @param type Plot type.
#' @param p The panel's plot from `epidist`.
#' @return A data frame, or `NULL`. It warns when a delay has true values
#'   that cannot be drawn.
#' @keywords internal
.edt_panel_truth <- function(true_values, delay, family, type, p) {
  same <- true_values$delay == delay
  rows <- unique(true_values[same, c("mean", "sd"), drop = FALSE])
  facet <- p$data$.facet[1]
  dpars <- .edt_family(family)$dpars
  out <- lapply(seq_len(NROW(rows)), function(i) {
    truth <- .edt_delay_truth(rows$mean[i], rows$sd[i], family)
    if (identical(type, "parameters")) {
      truth <- truth[names(truth) %in% p$data$parameter]
      return(data.frame(
        .facet = rep(facet, length(truth)), parameter = names(truth),
        value = unname(truth)
      ))
    }
    if (!all(dpars %in% names(truth))) {
      return(NULL)
    }
    x <- sort(unique(p$data$delay))
    delay_dist <- epidist::epidist_family_dist(family)
    true_args <- delay_dist$args(as.list(truth[dpars]))
    return(data.frame(
      .facet = facet, truth = i, delay = x,
      density = do.call(delay_dist$d, c(list(x), true_args))
    ))
  })
  if (any(vapply(out, is.null, logical(1)))) {
    cli_warn(
      "Cannot draw the true {.val {family}} delay {.val {delay}} from its
       mean and standard deviation, so it has no true line."
    )
  }
  return(unique(do.call(rbind, out)))
}

#' True values for the covariates of the draws
#' @param true_values `NULL` or a data frame of true values.
#' @param draws Draws to match.
#' @param estimated Names of columns that hold estimates.
#' @return The rows of `true_values` whose shared covariate columns match a
#'   row of `draws`.
#' @keywords internal
.edt_covariate_truth <- function(true_values, draws, estimated) {
  if (is.null(true_values)) {
    return(NULL)
  }
  shared <- setdiff(intersect(names(true_values), names(draws)), c(
    estimated, "delay", "event", "from", "to", "family"
  ))
  shared <- shared[!startsWith(shared, ".")]
  if (length(shared) == 0) {
    return(true_values)
  }
  key <- function(x) {
    return(do.call(paste, c(lapply(shared, function(b) {
      return(as.character(x[[b]]))
    }), sep = "\r")))
  }
  return(true_values[key(true_values) %in% key(draws), , drop = FALSE])
}

#' True values for the pathways of one panel's delay
#'
#' Delays between the same events share a label, so their true values are
#' told apart by `delay_pathways`. A label that is one delay in both the draws
#' and the true values needs no match on the pathways, which can then differ
#' between the simulation and the fit.
#' @param true_values `NULL` or a data frame, as in [.edt_panel_truth()].
#' @param d Draws of the panel's delay.
#' @param draws Draws of every delay.
#' @return The rows of `true_values` that the panel can use.
#' @keywords internal
.edt_pathway_truth <- function(true_values, d, draws) {
  if (!all(vapply(list(true_values, draws), function(x) {
    return("delay_pathways" %in% names(x))
  }, logical(1)))) {
    return(true_values)
  }
  same <- true_values$delay == d$delay[1]
  paths <- unique(draws$delay_pathways[draws$delay == d$delay[1]])
  true_paths <- unique(true_values$delay_pathways[same])
  if (length(true_paths) <= 1L && length(paths) == 1L) {
    return(true_values)
  }
  keep <- same & true_values$delay_pathways == d$delay_pathways[1]
  return(true_values[keep, , drop = FALSE])
}

#' True values of one delay
#'
#' Gives the delay's mean and standard deviation and, for the families
#' [.edt_from_moments()] can invert, its distributional parameters in `brms`
#' names.
#' @param mean,sd Mean and standard deviation of the delay.
#' @param family Family name.
#' @return A named numeric vector.
#' @keywords internal
.edt_delay_truth <- function(mean, sd, family) {
  dpars <- unlist(.edt_from_moments(family, mean, sd))
  return(c(dpars, mean = mean, sd = sd))
}

#' Panel label of each delay draw
#' @param draws Delay draws.
#' @return A character vector.
#' @keywords internal
.edt_delay_label <- function(draws) {
  if (!"delay_pathways" %in% names(draws)) {
    return(draws$delay)
  }
  return(paste0(draws$delay, " (", draws$delay_pathways, ")"))
}

#' Probability draws in long format for plotting
#'
#' A probability that is the same for every event in every draw is shown
#' once. Otherwise it is shown for each event.
#' @param draws Output of [epidisttree_prob_draws()].
#' @param cols The probability columns to show.
#' @return A data frame with `.row`, `.variable` and `.value`. `.variable`
#'   is a factor in the order shown.
#' @keywords internal
.edt_prob_long <- function(draws, cols) {
  row_id <- if (".row" %in% names(draws)) draws$.row else rep(1L, nrow(draws))
  # `$` on a tibble warns for a missing column. `NULL` means no events.
  event <- if ("event" %in% names(draws)) draws$event
  draw <- if (".draw" %in% names(draws)) draws$.draw else seq_len(nrow(draws))
  pieces <- lapply(cols, function(col) {
    x <- draws[[col]]
    if (!is.null(event)) {
      varies <- tapply(x, paste(row_id, draw), function(v) {
        return(length(unique(v)) > 1)
      })
      if (any(varies)) {
        return(data.frame(
          .row = row_id, .variable = .edt_prob_label(paste0(col, ":", event)),
          .value = x
        ))
      }
      keep <- event == event[1]
      return(data.frame(
        .row = row_id[keep], .variable = .edt_prob_label(col),
        .value = x[keep]
      ))
    }
    return(data.frame(
      .row = row_id, .variable = .edt_prob_label(col), .value = x
    ))
  })
  long <- do.call(rbind, pieces)
  long$.row <- factor(long$.row)
  long$.variable <- factor(
    long$.variable,
    levels = rev(unique(long$.variable))
  )
  long$.panel <- .edt_prob_panel(as.character(long$.variable))
  return(long)
}

#' True probabilities as a named vector for plotting
#'
#' A probability plotted once for every event takes each distinct true value,
#' and one plotted for each event takes that event's.
#' @param true_values A data frame with `event` and the true values.
#' @param cols The plotted columns of the draws.
#' @param plotted Labels of the plotted parameters.
#' @return A named numeric vector.
#' @keywords internal
.edt_prob_truth <- function(true_values, cols, plotted) {
  cols <- intersect(cols, names(true_values))
  values <- lapply(cols, function(col) {
    x <- true_values[[col]]
    if (.edt_prob_label(col) %in% plotted) {
      x <- unique(x)
      return(stats::setNames(x, rep(col, length(x))))
    }
    return(stats::setNames(x, paste0(col, ":", true_values$event)))
  })
  return(unlist(values))
}

#' The panel of each plotted parameter
#' @param labels Output of [.edt_prob_label()].
#' @return `"Days"` for a kernel scale and `"Probability"` otherwise.
#' @keywords internal
.edt_prob_panel <- function(labels) {
  return(ifelse(startsWith(labels, "Kernel"), "Days", "Probability"))
}

#' Readable labels of probabilities
#' @param x `perror` or `pmiss`, followed by `:` and an event name for one
#'   event's probability, or an error-family parameter such as
#'   `errorscale` or `errorthetalaplace`.
#' @return A character vector.
#' @keywords internal
.edt_prob_label <- function(x) {
  out <- ifelse(startsWith(x, "perror"), "Error", "Missing")
  out[x == "errorscale"] <- "Kernel scale"
  out[x == "errorsd"] <- "Kernel sd"
  theta <- startsWith(x, "errortheta")
  out[theta] <- paste0(
    "Mixing weight (", sub("^errortheta", "", x[theta]), ")"
  )
  event <- ifelse(grepl(":", x, fixed = TRUE), sub("^[^:]*:", "", x), "")
  by_event <- nzchar(event)
  out[by_event] <- paste0(out[by_event], " (", event[by_event], ")")
  return(out)
}

#' Check `ggplot2` is installed
#' @return `NULL`, invisibly.
#' @keywords internal
.edt_check_ggplot2 <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    cli_abort(c(
      "The {.pkg ggplot2} package is needed to plot.",
      i = "Install it with {.code install.packages(\"ggplot2\")}."
    ))
  }
  return(invisible(NULL))
}
