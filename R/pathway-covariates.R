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
#' @return The derived covariates, with two attributes. `values` is a list
#'   with each derived covariate's value for each pathway, named by pathway.
#'   `named` holds those of them taken from the pathway's name (see
#'   [.edt_value_from_name()]), for the covariates with any.
#' @keywords internal
.edt_pathway_covariates <- function(
  data, vars, pathways = attr(data, "structure")$pathways,
  known = !.edt_is_open(data$edt_paths)
) {
  values <- named <- list()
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
    given <- lengths(each) > 0L
    each <- .edt_value_from_name(each, pathways)
    if (!all(lengths(each) == 1L) || length(unique(unlist(each))) < 2L) {
      next
    }
    values[[v]] <- stats::setNames(unlist(each), pathways)
    if (!all(given)) named[[v]] <- values[[v]][!given]
  }
  out <- as.character(names(values))
  attr(out, "values") <- values
  attr(out, "named") <- named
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
  return(cli_abort(c(
    "A formula covariate is missing for some individuals.",
    items,
    stats::setNames(advice, rep("i", length(advice)))
  )))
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
#'   from the pathway, from [.edt_used_pathway_covariates()]. The attribute
#'   `edt_named_values` of `data` holds the values taken from the name of a
#'   pathway, for [.edt_inform_named_values()].
#' @keywords internal
.edt_model_covariates <- function(data, family, formula) {
  data <- .edt_set_attrs(data, .edt_info(data, family))
  attr(data, "edt_fixed") <- as.list(formula$pfix)
  vars <- setdiff(
    all.vars(brms::brmsterms(formula)$allvars),
    c("y", "n", .edt_vint_cols(attr(data, "structure")))
  )
  covs <- intersect(vars, names(data))
  # Filling a row hides that its value came from the name.
  named <- attr(.edt_pathway_covariates(data, covs), "named")
  data <- .edt_fill_pathway_covariates(data, covs)
  .edt_check_covariates(data, covs)
  derived <- .edt_used_pathway_covariates(data, formula)
  if (isTRUE(attr(data, "edt_open")) || length(derived) > 0) {
    attr(data, "edt_named_values") <- named
  }
  return(list(data = data, covs = covs, derived = derived))
}

#' Say which covariate values are taken from the name of a pathway
#'
#' No row gives these values, so the user is told what they are (see
#' [.edt_value_from_name()]).
#' @inheritParams .edt_inform_flat_prior
#' @return `NULL`, called for its message, which has the class
#'   `epidisttree_named_value`.
#' @keywords internal
.edt_inform_named_values <- function(data, args) {
  named <- attr(data, "edt_named_values")
  if (!"prior" %in% names(args) || length(named) == 0) {
    return(invisible(NULL))
  }
  pathways <- unlist(lapply(named, names))
  values <- unlist(named)
  covs <- rep(names(named), lengths(named))
  items <- sprintf(
    "{.field {covs[%1$d]}} is {.val {values[[%1$d]]}} for pathway
    {.val {pathways[[%1$d]]}}.",
    seq_along(values)
  )
  cli_inform(c(
    "No row gives the value of a covariate for some pathways, so it is taken
    from the pathway's name.",
    stats::setNames(items, rep("*", length(items))),
    i = "To set a value yourself, give it to a row known to be on that
    pathway."
  ), class = "epidisttree_named_value")
  return(invisible(NULL))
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
#' so the data inform only their weighted average, not each value, and the
#' pathway probabilities can rest on the priors when a pathway has no outcome
#' event.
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
  open_rows <- which(.edt_is_open(paths))
  for (nm in names(parts)) {
    used <- intersect(all.vars(parts[[nm]]$allvars), derived)
    for (v in used) {
      varies <- vapply(open_rows, function(i) {
        set <- which(.edt_may_take(paths[i], seq_along(values[[v]])))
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
            "missingness over them. If a pathway has no outcome event, a ",
            "case fatality ratio can rest on the priors."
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
  return(.edt_first_pathway_values(data, .edt_pathway_covariates(data, covs)))
}

#' Give rows their first possible pathway's value of each covariate
#'
#' Only rows with several possible pathways, or with no value, change.
#' @param data An `epidist_tree_model`.
#' @param derived The covariates derived from the pathway, from
#'   [.edt_pathway_covariates()]. Those not in `data` are left out.
#' @return `data` with these values.
#' @keywords internal
.edt_first_pathway_values <- function(data, derived) {
  values <- attr(derived, "values")
  several <- .edt_is_open(data$edt_paths)
  for (v in intersect(derived, names(data))) {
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

#' Whether each row has more than one possible pathway
#' @param paths The `edt_paths` of each row, with a bit for each possible
#'   pathway.
#' @return A logical vector.
#' @keywords internal
.edt_is_open <- function(paths) {
  return(bitwAnd(paths, paths - 1L) > 0L)
}

#' Whether a pathway is possible for each row
#' @inheritParams .edt_is_open
#' @param g Pathway, one for every row or one per row. With one row, it can be
#'   several pathways.
#' @return A logical vector.
#' @keywords internal
.edt_may_take <- function(paths, g) {
  return(bitwAnd(paths, 2L^(g - 1L)) > 0L)
}

#' Covariates of a fit derived from the pathway
#'
#' A fit whose parameters use covariates derived from the pathway has a row
#' for each pathway of each individual (see [.edt_pathway_rows()]), and
#' each row holds the covariates of its own pathway. So these covariates
#' are those the parameters other than the pathway probabilities use that
#' are constant within each pathway and differ between pathways, as
#' [.edt_pathway_covariates()] finds them in the data. The fitted data
#' hold only the model's columns, so they are read from these.
#' @param object A fit of an `epidist_tree_model`.
#' @return As [.edt_pathway_covariates()].
#' @keywords internal
.edt_fit_pathway_covariates <- function(object) {
  return(.edt_data_pathway_covariates(
    object$data, object$formula, .edt_info(object)$structure$pathways
  ))
}

#' Covariates derived from the pathway in data with a pathway column
#'
#' As [.edt_fit_pathway_covariates()], from the data and formula, for data
#' such as a fit's that hold `edt_pathway` but not the individual of each
#' row.
#' @param data Data with an `edt_pathway` column.
#' @param formula The model formula.
#' @param pathways The pathway names.
#' @return As [.edt_pathway_covariates()].
#' @keywords internal
.edt_data_pathway_covariates <- function(data, formula, pathways) {
  fd <- as.data.frame(data)
  none <- character(0)
  attr(none, "values") <- list()
  if (is.null(formula) || is.null(fd[["edt_pathway"]])) {
    return(none)
  }
  # Each row of a fit holds the covariates of its own pathway.
  return(.edt_used_pathway_covariates(
    fd, formula, pathways,
    known = rep(TRUE, nrow(fd))
  ))
}

#' Data with the pathway covariates of a fit
#'
#' Rows with several possible pathways take their first possible
#' pathway's value of each covariate derived from the pathway. With
#' `copies`, each individual then has a row for each pathway, as in the
#' fit (see [.edt_pathway_rows()]).
#' @param object A fit of an `epidist_tree_model`.
#' @param data An `epidist_tree_model`.
#' @param copies Whether to add a row for each pathway.
#' @return `data` with these covariates.
#' @keywords internal
.edt_pathway_data <- function(object, data, copies = TRUE) {
  derived <- .edt_fit_pathway_covariates(object)
  if (length(derived) == 0 || is.null(data$edt_paths)) {
    return(data)
  }
  data <- .edt_first_pathway_values(data, derived)
  if (!copies) {
    return(data)
  }
  n_g <- length(.edt_info(object)$structure$pathways)
  attrs <- .edt_extra_attrs(data)
  out <- .edt_pathway_rows(as.data.frame(data), derived, n_g)
  rownames(out) <- NULL
  out <- .edt_set_attrs(out, attrs)
  class(out) <- class(data)
  return(out)
}
