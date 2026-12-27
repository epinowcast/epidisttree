#' Keep the `epidisttree_delay_draws` class through `dplyr` verbs
#'
#' Base subsetting, renaming and the `dplyr` verbs keep the
#' `epidisttree_delay_draws` class, and with it the
#' [plot()][plot.epidisttree_delay_draws] method.
#'
#' @param x,.data,data An `epidisttree_delay_draws` object.
#' @param template,i,cols,value,...,.add,.drop Passed to the underlying
#'   method.
#' @return The modified object with the `epidisttree_delay_draws` class.
#' @name epidisttree_delay_draws
#' @family postprocess
NULL

#' @rdname epidisttree_delay_draws
#' @method [ epidisttree_delay_draws
#' @export
`[.epidisttree_delay_draws` <- function(x, ...) {
  out <- NextMethod()
  return(.edt_restore_delay_draws(out))
}

#' @rdname epidisttree_delay_draws
#' @method names<- epidisttree_delay_draws
#' @export
`names<-.epidisttree_delay_draws` <- function(x, value) { # nolint
  out <- NextMethod()
  return(.edt_restore_delay_draws(out))
}

#' @rdname epidisttree_delay_draws
#' @exportS3Method dplyr::dplyr_reconstruct
dplyr_reconstruct.epidisttree_delay_draws <- function(data, template) {
  out <- NextMethod()
  return(.edt_restore_delay_draws(out))
}

# The `data.frame` and `grouped_df` methods already reconstruct the object,
# so calling the generic without the class avoids restoring it twice.

#' @rdname epidisttree_delay_draws
#' @exportS3Method dplyr::dplyr_row_slice
dplyr_row_slice.epidisttree_delay_draws <- function(data, i, ...) {
  out <- dplyr::dplyr_row_slice(.edt_drop_delay_draws_class(data), i, ...)
  return(.edt_restore_delay_draws(out))
}

#' @rdname epidisttree_delay_draws
#' @exportS3Method dplyr::dplyr_col_modify
dplyr_col_modify.epidisttree_delay_draws <- function(data, cols) {
  out <- dplyr::dplyr_col_modify(.edt_drop_delay_draws_class(data), cols)
  return(.edt_restore_delay_draws(out))
}

#' @rdname epidisttree_delay_draws
#' @exportS3Method dplyr::group_by
group_by.epidisttree_delay_draws <- function(.data, ..., .add = FALSE,
                                             .drop = TRUE) {
  out <- NextMethod()
  return(.edt_restore_delay_draws(out))
}

#' @rdname epidisttree_delay_draws
#' @exportS3Method dplyr::ungroup
ungroup.epidisttree_delay_draws <- function(x, ...) {
  out <- NextMethod()
  return(.edt_restore_delay_draws(out))
}

# The class does not inherit from `epidist_delay_draws`, which records one
# delay family for the whole object, as each delay can have its own family.

#' Mark draws as `epidisttree` delay draws
#' @param x A data frame of delay draws.
#' @return `x` as a `tibble` with the `epidisttree_delay_draws` class, which
#'   gives it [plot()][plot.epidisttree_delay_draws] and `autoplot()` methods.
#' @keywords internal
.edt_new_delay_draws <- function(x) {
  return(.edt_restore_delay_draws(tibble::as_tibble(x)))
}

#' Put the `epidisttree_delay_draws` class back on a data frame
#' @param data The result of a `dplyr` verb or subset.
#' @return `data` with `epidisttree_delay_draws` first among its classes, or
#'   `data` unchanged when it is not a data frame.
#' @keywords internal
.edt_restore_delay_draws <- function(data) {
  if (!is.data.frame(data)) {
    return(data)
  }
  class(data) <- unique(c("epidisttree_delay_draws", class(data)))
  return(data)
}

#' Drop the `epidisttree_delay_draws` class
#' @param data An `epidisttree_delay_draws` object.
#' @return `data` without the class.
#' @keywords internal
.edt_drop_delay_draws_class <- function(data) {
  class(data) <- setdiff(class(data), "epidisttree_delay_draws")
  return(data)
}
