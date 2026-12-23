#' Posterior draws of the line list once more dates are reported
#'
#' Projects the line list to a later observation date, as a nowcast of the
#' line list at the level of individuals.
#' Each individual already in the line list keeps the dates they have.
#' For each posterior draw, the true date of each of their events that is
#' not recorded is drawn given the dates they do have.
#' An unrecorded event is a candidate if it happens after the current
#' observation time, or after the individual's last contact date if they
#' have one.
#' A candidate is reported by `obs_date` if its true date is on or before
#' `obs_date` and the event is not missing, which has probability
#' `1 - pmiss`.
#' A newly reported date is wrong with probability `perror`, as in the model.
#' An unrecorded event that happened before the candidate time
#' stays unrecorded, as the model treats it as missing.
#'
#' People who are not yet in the line list are not added.
#' This is a projection of what is still to be reported for the people
#' already in it.
#' The model must be fitted with an observation date.
#'
#' @inheritParams epidisttree_date_draws
#' @param obs_date The date to project the line list to, a `Date`, or `Inf`
#'   for the fully reported line list.
#'   Wrong dates fall between `date_min` and `obs_date`, or the latest true
#'   date of the individual when `obs_date` is `Inf`.
#' @return A `tibble` in the long format of `tidybayes`, with one row per
#'   individual, event in their pathway and draw. Columns are the strata
#'   columns, as in [epidisttree_date_draws()], `.row`,
#'   `.chain`, `.iteration`, `.draw`, `id`, `pathway`, `event`, the
#'   `recorded` date now (`NA` if unrecorded), the sampled true `date`, the
#'   `projected` date the event is recorded on by `obs_date` (`NA` if it is
#'   not recorded) and `new`, whether the event is newly recorded.
#'   Count the rows with a `projected` date by report date and event to
#'   give the projected reports in each draw.
#' @family postprocess
#' @examples
#' \dontrun{
#' delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
#' sim <- simulate_epidisttree(
#'   100, delays,
#'   mean = c(3, 5), sd = c(2, 3),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01"),
#'   obs_date = as.Date("2025-02-15")
#' )
#' data <- as_epidist_tree_model(
#'   sim$observed, delays,
#'   obs_date = as.Date("2025-02-15"), date_min = as.Date("2025-01-01")
#' )
#' fit <- epidist::epidist(
#'   data,
#'   formula = mu ~ 1, family = brms::lognormal(),
#'   chains = 2, cores = 2, refresh = 0
#' )
#' projected <- epidisttree_projected_draws(
#'   fit,
#'   obs_date = as.Date("2025-03-01"), ndraws = 50
#' )
#' dplyr::count(
#'   dplyr::filter(projected, !is.na(projected)),
#'   .draw, event, projected
#' )
#' }
#' @export
epidisttree_projected_draws <- function(object, newdata = NULL,
                                        obs_date = Inf, ndraws = NULL, ...) {
  assert_scalar(obs_date)
  obs_date <- as.Date(obs_date)
  rows <- .edt_pathway_data(object, .edt_individual_rows(object, newdata))
  pp <- .edt_prepare(object, rows, ndraws, ...)
  return(tibble::as_tibble(.edt_date_rows(pp$prep, rows, function(s) {
    return(.edt_row_projection(s, pp$index, obs_date, attr(rows, "date_min")))
  }, strata = .edt_individual_strata(object, rows))))
}

#' Long projected draws of one row's reports
#' @param s One row's samples, as passed to `fun` by [.edt_date_rows()].
#' @param index The `index` of [.edt_prepare()] for the draws.
#' @param obs_date The date to project to.
#' @param date_min The first day a wrong date can fall on.
#' @return A data frame as returned by [epidisttree_projected_draws()].
#' @keywords internal
.edt_row_projection <- function(s, index, obs_date, date_min) {
  out <- .edt_row_draws(s, index)
  n_s <- nrow(s$true)
  true <- as.vector(s$true)
  recorded <- as.numeric(rep(s$recorded, each = n_s))
  late <- !is.na(true) & is.na(recorded) & true > s$tcens &
    true <= as.numeric(obs_date)
  pmiss <- .edt_stack_draws(s, "pmiss")[, s$ev, drop = FALSE]
  perror <- .edt_stack_draws(s, "perror")[, s$ev, drop = FALSE]
  is_new <- late & stats::runif(length(true)) >= as.vector(pmiss)
  wrong <- is_new & stats::runif(length(true)) < as.vector(perror)
  projected <- ifelse(is_new, true, recorded)
  if (any(wrong)) {
    last <- as.numeric(obs_date)
    if (!is.finite(last)) last <- max(true, na.rm = TRUE)
    at <- which(wrong)
    projected[at] <- .edt_project_wrong(
      s, (at - 1L) %% n_s + 1L, true[at], as.numeric(date_min), last
    )
  }
  # A draw has only the events of its pathway.
  keep <- rep(TRUE, length(true))
  if (length(unique(s$pathway)) > 1L) keep <- !is.na(true)
  out$projected <- as.Date(projected[keep])
  out$new <- is_new[keep]
  out$error <- NULL
  return(out[c(
    setdiff(names(out), c("date", "projected", "new")),
    "date", "projected", "new"
  )])
}

#' Stack a parameter of each draw's pathway into a draw by event matrix
#' @param s One row's samples, as passed to `fun` by [.edt_date_rows()].
#' @param name `"pmiss"` or `"perror"`.
#' @return A draw by event matrix.
#' @keywords internal
.edt_stack_draws <- function(s, name) {
  n_s <- length(s$pick)
  out <- .edt_event_matrix(s$pars[[1]][[name]], n_s, s$n_events)
  for (j in seq_along(s$pars)[-1]) {
    m <- .edt_event_matrix(s$pars[[j]][[name]], n_s, s$n_events)
    out[s$pick == j, ] <- m[s$pick == j, ]
  }
  return(out)
}

#' Draw wrong dates for newly reported events
#' @param s One row's samples, as passed to `fun` by [.edt_date_rows()].
#' @param draw The draw of each wrong date.
#' @param true The true dates, as days since 1970-01-01.
#' @param first,last First and last day a wrong date can take.
#' @return Wrong dates, as days since 1970-01-01.
#' @keywords internal
.edt_project_wrong <- function(s, draw, true, first, last) {
  out <- numeric(length(draw))
  n_win <- last - first + 1
  for (j in seq_along(s$pars)) {
    at <- which(s$pick[draw] == j)
    if (length(at) == 0L) next
    pars <- s$pars[[j]]
    n_s <- length(s$pick)
    ds <- draw[at]
    out[at] <- .edt_draw_wrong(
      last - sample.int(n_win, length(at), replace = TRUE) + 1, true[at],
      first, last, .edt_error_parts(pars),
      .edt_error_theta(pars, n_s)[ds, , drop = FALSE],
      .edt_draw_sizes(pars, n_s, ds),
      min(pars$error_reach, n_win - 1)
    )
  }
  return(out)
}
