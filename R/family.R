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
  # Holds the prior, the reach of an error kernel, the names of the parameters
  # the model fixes, the algorithm and `data2`, for a refit, see .edt_refit().
  # It also holds the row of each person, see .edt_people().
  fam$edt_store <- new.env(parent = emptyenv())
  # Dispatches `epidist::epidist_delay_family()`.
  class(fam) <- c("epidisttree_family", class(fam))
  return(fam)
}

#' Distributional parameters of an `epidisttree` model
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
  key <- .edt_unique_key(pathways, "pathway", "pathway probability")
  return(paste0("ppath", key[-1]))
}

#' Per-event offset parameter names
#'
#' Each event has an offset to `perror` and to `pmiss` on the logit scale.
#' @param events Event names.
#' @return A list with `perror` and `pmiss`, each the parameter name
#'   followed by the lower case letters of each event name, in event order.
#' @keywords internal
.edt_offset_dpars <- function(events) {
  key <- .edt_unique_key(events, "event", "offset")
  return(list(perror = paste0("perror", key), pmiss = paste0("pmiss", key)))
}

#' Keys of names that parameters are named after
#' @param x Names of events or pathways.
#' @param what What `x` names, `"event"` or `"pathway"`.
#' @param of What the parameters are, for the message.
#' @return The keys, from [.edt_name_key()]. It stops when one is empty or
#'   repeated.
#' @keywords internal
.edt_unique_key <- function(x, what, of) {
  key <- .edt_name_key(x)
  if (!all(nzchar(key)) || anyDuplicated(key)) {
    label <- paste0(toupper(substr(what, 1, 1)), substring(what, 2))
    cli_abort(c(
      "{label} names must give unique {of} parameter names.",
      i = "They use only the lower case letters of each {what} name.
      Rename the {what}s."
    ))
  }
  return(key)
}
