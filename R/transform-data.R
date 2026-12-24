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
  # Rows with different possible pathways stay apart. The day of the window is
  # set once rows are merged.
  by_cols <- unique(c(
    "y", setdiff(vint, c("edt_stratum", "edt_curve", "edt_unit")), "edt_paths",
    setdiff(covs, "root_day")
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
    agg <- .edt_add_window_rows(agg, attr(data, "edt_W"))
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
  attr(agg, "edt_people") <- .edt_people(data, agg, by_cols)
  class(agg) <- class(data)
  n_agg <- sum(agg$n > 0)
  if (n_agg < nrow(data)) {
    cli_inform(
      "Aggregated {nrow(data)} individuals to {n_agg} unique patterns."
    )
  }
  return(agg)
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

#' Whether model data have a row for each pathway of an individual
#' @param data Model data after [epidist::epidist_transform_data()].
#' @return `TRUE` or `FALSE`.
#' @keywords internal
.edt_has_pathway_rows <- function(data) {
  unit <- data[["edt_unit"]]
  return(!is.null(unit) && anyDuplicated(unit[unit > 0]) > 0)
}
