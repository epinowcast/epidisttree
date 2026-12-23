#' Indices that are missing as zero
#' @param x An integer vector with `NA` for none.
#' @return `x` with `NA` replaced by `0`.
#' @keywords internal
.edt_or_zero <- function(x) {
  x[is.na(x)] <- 0L
  return(x)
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
    st, nrow(attr(data, "delays")), any(ix$all_occurred_key == 0L),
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
#' @return An integer matrix with a row for each component and seven columns.
#'   The columns are the pathway (1), whether it is possible (2), its closed
#'   form index or 0 (3), its `all_occurred_key` and `all_wrong_key` (4 and 5),
#'   the component of each individual in turn (6, the `unit` array) and whether
#'   it is a within-day row (7).
#' @keywords internal
.edt_pack_crow <- function(comp, ix) {
  return(cbind(
    comp$crow,
    .edt_scatter(cbind(ix$all_occurred_key, ix$all_wrong_key), comp$crow[, 3]),
    comp$unit,
    .edt_scatter(cbind(ix$within_day), comp$crow[, 3])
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
