#' The rows of a `brmsprep` as model data
#'
#' `brms` keeps the arrays of the Stan data that the fit was given when it
#' prepares other rows, so whatever depends on the rows is built from this.
#' @inheritParams epidisttree-predict
#' @return An `epidist_tree_model` with the columns of [.edt_vint_cols()], `y`
#'   and `n`, and the settings of the fit.
#' @keywords internal
.edt_prep_data <- function(prep) {
  info <- .edt_family_info(prep)
  cols <- .edt_vint_cols(info$structure)
  out <- lapply(stats::setNames(nm = cols), function(col) {
    return(as.integer(prep$data[[.edt_vint_name(prep, col)]]))
  })
  out$y <- as.integer(prep$data$Y)
  out$n <- as.numeric(prep$data$vreal1)
  if (!.edt_prep_pathway_rows(prep)) {
    # Each individual is one row, which new data from two sources may number
    # the same.
    own <- out$edt_unit > 0L
    out$edt_unit[own] <- seq_len(sum(own))
  }
  info$error_reach <- .edt_error_or_default_reach(
    prep$data$edt_error_reach, info
  )
  info$edt_fixed <- Filter(.edt_fixed_dpar, prep$dpars)
  return(.edt_set_attrs(
    new_epidist_tree_model(tibble::as_tibble(out)),
    info[intersect(.edt_attrs(), names(info))]
  ))
}

#' Whether a fit has a row for each pathway of an individual
#' @inheritParams epidisttree-predict
#' @return `TRUE` or `FALSE`, from the block size in the Stan data (see
#'   [.edt_block_size()]).
#' @keywords internal
.edt_prep_pathway_rows <- function(prep) {
  return(isTRUE(prep$data$edt_entry_reach[3] > 0))
}

#' The pathways of each individual in a `brmsprep`
#' @inheritParams epidisttree-predict
#' @param cache An environment from [.edt_cache_of()], or `NULL`.
#' @return Output of [.edt_components()].
#' @keywords internal
.edt_prep_components <- function(prep, cache = .edt_cache_of(prep)) {
  .edt_cache_sync(cache, prep)
  if (!is.null(cache$components)) {
    return(cache$components)
  }
  rows <- .edt_prep_data(prep)
  .edt_check_pathway_rows(prep, rows)
  out <- .edt_components(rows)
  if (!is.null(cache)) cache$components <- out
  return(out)
}

#' Stop when an individual lacks a row for one of the pathways
#'
#' A fit with a covariate that follows the pathway needs each individual's
#' covariates under every pathway.
#' @inheritParams epidisttree-predict
#' @param data Output of [.edt_prep_data()].
#' @return `NULL`, invisibly, or an error.
#' @keywords internal
.edt_check_pathway_rows <- function(prep, data) {
  if (!.edt_prep_pathway_rows(prep)) {
    return(invisible(NULL))
  }
  pathways <- seq_along(attr(data, "structure")$pathways)
  each <- split(data$edt_pathway, data$edt_unit)
  each <- each[as.character(unique(data$edt_unit[data$n > 0]))]
  whole <- vapply(each, function(g) {
    return(identical(sort(g), pathways))
  }, logical(1))
  if (!all(whole)) {
    cli_abort(c(
      "{sum(!whole)} individual{?s} in {.arg newdata} do{?es/} not have one
      row for each pathway.",
      i = "The model has a covariate that follows the pathway, so it needs
      the rows of {.code fit$data} with the same {.field edt_unit}."
    ))
  }
  return(invisible(NULL))
}

#' The root curves of a `brmsprep`
#' @inheritParams epidisttree-predict
#' @return The numbers of the curves that have rows for the days of the root
#'   window, sorted.
#' @keywords internal
.edt_prep_curves <- function(prep) {
  in_window <- prep$data[[.edt_vint_name(prep, "edt_unit")]] == 0
  curves <- prep$data[[.edt_vint_name(prep, "edt_curve")]]
  return(sort(unique(curves[in_window])))
}

#' The rows of a `brmsprep` that hold the days of a root curve
#'
#' Other rows can hold no individuals too, such as those of an individual
#' under another pathway and the padding of [.edt_block_layout()].
#' @inheritParams epidisttree-predict
#' @param curve The number of the curve, its `edt_curve`.
#' @return The rows in the order of the days (see [.edt_window_rows()]).
#' @keywords internal
.edt_window_days <- function(prep, curve) {
  row_data <- function(col) {
    return(prep$data[[.edt_vint_name(prep, col)]])
  }
  days <- which(row_data("edt_unit") == 0 & row_data("edt_curve") == curve)
  n_days <- .edt_family_info(prep)$edt_W
  if (length(days) != n_days) {
    cli_abort(c(
      "The data have {length(days)} row{?s} for the {n_days} day{?s} of the
      root window.",
      i = "The root curve is read from the rows of {.code fit$data} with an
      {.field edt_unit} of 0. Add them to {.arg newdata}, with the
      {.field edt_curve} of its rows."
    ))
  }
  return(days[order(-row_data("edt_tref")[days])])
}

#' The Stan arrays for the rows of a `brmsprep`
#'
#' Rows are grouped into strata by the draws of their parameters, as the
#' covariates are not in `prep`. A stratum is a run of rows, so rows in any
#' order can be used.
#' @inheritParams epidisttree-predict
#' @return The arrays of [.edt_row_arrays()], with the stratum of each row
#'   under the name `brms` gives it.
#' @keywords internal
.edt_prep_arrays <- function(prep) {
  rows <- .edt_prep_data(prep)
  spec <- .edt_family_info(prep)$spec
  has <- .edt_prep_components(prep)$cmp[, 2] > 0
  if ("lroot" %in% spec$dpars) {
    for (curve in unique(rows$edt_curve[has])) .edt_window_days(prep, curve)
    # The curves are numbered in the order they are passed to Stan.
    rows$edt_curve <- match(rows$edt_curve, .edt_prep_curves(prep))
  }
  free <- setdiff(
    spec$dpars, c(names(attr(rows, "edt_fixed")), "lroot")
  )
  hashes <- lapply(stats::setNames(nm = free), function(dpar) {
    x <- .edt_dpar_rows(prep, dpar)
    return(apply(x, 2, rlang::hash))
  })
  key <- do.call(paste, c(
    unname(hashes),
    list(
      rows$edt_win, rows$edt_ewin, .edt_is_inf(rows$edt_tobs), rows$edt_curve
    )
  ))
  starts <- has & (c(TRUE, key[-1] != key[-length(key)]) |
    !c(FALSE, has[-length(has)]))
  # Rows without an individual take the stratum of the row before them.
  rows$edt_stratum <- pmax(cumsum(starts), 1L)
  first <- which(starts)
  attr(rows, "edt_srow") <- first
  attr(rows, "edt_spmf") <- vapply(spec$delay, function(dpars) {
    pmf_key <- do.call(paste, c(
      list(rep("", nrow(rows))),
      unname(hashes[intersect(c(dpars, "pgrowth"), free)])
    ))[first]
    return(match(pmf_key, unique(pmf_key)))
  }, integer(length(first)))
  attr(rows, "edt_spmf") <- matrix(
    attr(rows, "edt_spmf"),
    nrow = length(first)
  )
  out <- .edt_row_arrays(rows, .edt_pairs(attr(rows, "structure")))
  out[[.edt_vint_name(prep, "edt_stratum")]] <- rows$edt_stratum
  return(out)
}
