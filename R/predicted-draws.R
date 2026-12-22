#' Posterior predictive draws of the recorded dates
#'
#' Replicates the recorded dates of every individual in the line list, for
#' each posterior draw, as the date-level counterpart of
#' `tidybayes::add_predicted_draws()`. Comparing these replicates with the
#' recorded dates is a posterior predictive check of the whole observation
#' model: the delays, missingness, errors, right censoring and right
#' truncation.
#'
#' For each draw, the true date of the root event is drawn from its
#' posterior given the individual's recorded dates, and the later true dates
#' are simulated forward from the delays. An event is recorded if it has
#' happened by the observation time and is not missing, which has
#' probability `1 - pmiss`. When no row is censored and the model fixes
#' `pmiss` (see [as_epidist_tree_model()]), each replicate instead
#' records the events the individual has recorded. A recorded date is
#' wrong with probability
#' `perror`, in which case it comes from the error family (see
#' [epidisttree_family()]), by default uniform from `date_min` to the
#' observation time or the last contact date. As the likelihood is conditioned
#' on at least one recorded date, so are the replicates. The model is fitted to
#' unique patterns of recorded dates, so each row is expanded to one individual
#' per count in `n`.
#'
#' @inheritParams epidisttree_prob_draws
#' @param newdata Rows to replicate, either the fitted data or an
#'   `epidist_tree_model` from [as_epidist_tree_model()].
#'   Defaults to the fitted data, so every individual in the line list.
#' @return A `tibble` in the long format of `tidybayes`, with one row per
#'   individual, event in their pathway and draw. Columns are the strata
#'   columns of `newdata` (the variables in the model's formulas, less any
#'   derived from the pathway, which follow the sampled `pathway`), `.row`
#'   (the row of `newdata`), `.chain`, `.iteration`, `.draw`, `id` (the
#'   `id` column given to [as_epidist_tree_model()], or an individual
#'   numbered across rows after expanding each by `n`; a row with an `id`
#'   and a count above one gives each of its individuals that `id`),
#'   `pathway`, `event`,
#'   the `recorded` date, the replicated recorded
#'   date `.prediction` (`NA` where unrecorded) and `error`, whether the
#'   replicated date is wrong (`NA` where unrecorded).
#' @family postprocess
#' @examples
#' \dontrun{
#' delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
#' sim <- simulate_epidisttree(
#'   100, delays,
#'   mean = c(3, 5), sd = c(2, 3),
#'   start = as.Date("2025-01-01"), end = as.Date("2025-03-01")
#' )
#' data <- as_epidist_tree_model(sim$observed, delays)
#' fit <- epidist::epidist(
#'   data,
#'   formula = mu ~ 1, family = brms::lognormal(),
#'   chains = 2, cores = 2, refresh = 0
#' )
#' head(epidisttree_predicted_draws(fit, ndraws = 20))
#' }
#' @export
epidisttree_predicted_draws <- function(object, newdata = NULL,
                                        ndraws = NULL, ...) {
  fit_data <- .edt_fit_data(object)
  if (is.null(newdata)) {
    newdata <- fit_data
  }
  assert_data_frame(newdata, min.rows = 1)
  assert_names(
    names(newdata),
    must.include = c(.edt_vint_cols(attr(fit_data, "structure")), "n")
  )
  # The fit's attributes describe the model, so they fill in any that
  # `newdata` lacks.
  newdata <- .edt_set_attrs(newdata, .edt_info(object), overwrite = FALSE)
  newdata <- .edt_pathway_data(object, .edt_drop_window_rows(newdata))
  pp <- .edt_prepare(object, newdata, ndraws, ...)
  return(tibble::as_tibble(.edt_predicted_draws(
    pp$prep, newdata, pp$index,
    strata = .edt_individual_strata(object, newdata)
  )))
}

#' The strata columns of draws for individuals
#'
#' A covariate derived from the pathway is left out, as it follows the
#' pathway each draw samples, which has its own column.
#' @param object A fit.
#' @param newdata The rows of the draws.
#' @return A data frame of the other strata columns, or `NULL` without any.
#' @keywords internal
.edt_individual_strata <- function(object, newdata) {
  strata <- .edt_strata_cols(object, newdata)
  strata <- strata[setdiff(names(strata), .edt_fit_pathway_covariates(object))]
  if (length(strata) == 0) {
    return(NULL)
  }
  return(strata)
}

#' Long posterior predictive draws of the recorded dates from a `brmsprep`
#' @inheritParams .edt_delay_draws
#' @param data The rows of `prep`, with a count `n` for each.
#' @return A data frame as returned by [epidisttree_predicted_draws()].
#' @keywords internal
.edt_predicted_draws <- function(prep, data, index, strata = NULL) {
  anchor <- as.numeric(.edt_row_anchor(data))
  counts <- .edt_row_counts(data)
  first_id <- cumsum(c(0L, counts))
  n_s <- nrow(index)
  unit <- data[["edt_unit"]]
  out <- lapply(which(counts > 0), function(i) {
    rw <- .edt_prep_row(i, prep)
    st <- rw$info$structure
    lpp <- .edt_row_lpp(prep, i)
    set <- if (is.null(lpp)) rw$g else .edt_paths_set(data, i)
    # Each pathway's parameters, from the individual's row for it.
    pars <- lapply(set, function(k) {
      at <- i
      if (!is.null(unit)) {
        at <- which(unit == unit[i] & data$edt_pathway == k)[1]
      }
      if (is.na(at) || at == i) {
        return(rw$pars)
      }
      return(.edt_row_pars(prep, at))
    })
    reps <- Map(function(k, p) {
      return(.edt_replicate(
        rw$dates, k, rw$tobs, rw$tref, rw$win, p, st, rw$info$max_delay,
        entry = rw$entry, copies = counts[i], ewin = rw$ewin, tcens = rw$tcens,
        upper = rw$upper
      ))
    }, set, pars)
    rep_dates <- reps[[1]]
    err <- attr(rep_dates, "error")
    # Each replicate takes the pathway it samples from its posterior.
    pick <- rep(1L, nrow(rep_dates))
    if (length(set) > 1L) {
      ups <- Map(function(k, p) {
        return(.edt_upward(
          rw$dates, k, rw$tobs, rw$tref, rw$win, p, st, rw$info$max_delay,
          entry = rw$entry, ewin = rw$ewin, tcens = rw$tcens, upper = rw$upper
        ))
      }, set, pars)
      pick <- unlist(lapply(seq_len(counts[i]), function(cp) {
        return(.edt_pick_pathway(set, ups, lpp))
      }))
      for (j in seq_along(set)[-1]) {
        at <- pick == j
        rep_dates[at, ] <- reps[[j]][at, ]
        err[at, ] <- attr(reps[[j]], "error")[at, ]
      }
    }
    ev <- which(colSums(st$active[set, , drop = FALSE]) > 0)
    n_rep <- nrow(rep_dates)
    ids <- if (".id" %in% names(data)) {
      rep(data$.id[i], counts[i])
    } else {
      first_id[i] + seq_len(counts[i])
    }
    d <- data.frame(
      .row = if (is.null(unit)) i else unit[i],
      index[rep(seq_len(n_s), counts[i] * length(ev)), , drop = FALSE],
      id = rep(rep(ids, each = n_s), length(ev)),
      pathway = rep(st$pathways[set[pick]], length(ev)),
      event = rep(st$events[ev], each = n_rep),
      recorded = rep(as.Date(anchor[i] + rw$dates[ev]), each = n_rep),
      .prediction = as.Date(anchor[i] + as.vector(rep_dates[, ev])),
      error = as.vector(err[, ev]),
      stringsAsFactors = FALSE
    )
    d$.data_row <- i
    return(d)
  })
  out <- do.call(rbind, out)
  if (!is.null(strata)) {
    out <- cbind(strata[out$.data_row, , drop = FALSE], out)
  }
  out$.data_row <- NULL
  rownames(out) <- NULL
  return(out)
}

#' The number of individuals in each row
#'
#' The fitted data are aggregated to unique patterns, with the number of
#' individuals of each in `n`.
#' @param data An `epidist_tree_model`, or the data of a fit.
#' @return An integer vector.
#' @keywords internal
.edt_row_counts <- function(data) {
  return(as.integer(round(data$n)))
}

#' The anchor date of each row
#'
#' Recorded dates are stored relative to the row's anchor, its earliest
#' recorded date. The fitted data are aggregated without the anchor, so it
#' is recovered from the first day of the row's root window, which is
#' `date_min`.
#' @param data An `epidist_tree_model`, or the data of a fit with its
#'   attributes.
#' @return A `Date` vector.
#' @keywords internal
.edt_row_anchor <- function(data) {
  if (".anchor" %in% names(data)) {
    return(data$.anchor)
  }
  return(as.Date(as.numeric(attr(data, "date_min")) - data$edt_tref))
}
