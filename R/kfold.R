#' Leave people out and refit
#'
#' [loo::kfold()] refits the model without some of the people and predicts
#' them, for one fold of people at a time.
#' [brms::reloo()] does so for each person that [loo::loo()] could not
#' approximate well.
#' Both work for every `epidisttree` fit, with one value for each person in the
#' order of the line list, as in [epidisttree-loo].
#'
#' A person is left out by lowering the count `n` of their row, which stays in
#' the data with a count of 0 when no one is left.
#' A row with a count of 0 adds nothing to the likelihood.
#' So the root window, `date_min`, `max_delay`, the basis of every smooth, the
#' priors and the levels of every factor are the same in each refit, and only
#' the data differ.
#' [loo::loo()] approximates the same refits.
#' All the rows of a person are left out together when a covariate follows the
#' pathway.
#' A level of a group effect that is only held by people left out has its
#' effect drawn from the distribution of the group.
#'
#' In the latent time model a person is predicted by the likelihood that
#' [brms::log_lik()] of the fit uses, which does not depend on anyone's
#' sampled times, so it can be compared with [loo::loo()] and with the model
#' of [as_epidist_tree_model()].
#'
#' Both stop before any refit when a fold leaves a coefficient with neither
#' data nor a prior of its own, such as that of a covariate level only held by
#' people who are left out.
#' They also stop when a term such as [brms::me()], whose value is estimated,
#' has a coefficient with a flat prior.
#' Set a prior on the coefficient, or keep the level in every fold with
#' `folds = "stratified"`.
#' The check also needs data from people whose pathway is known, so it can
#' refuse a fold that keeps only a few of them.
#' For a non-linear parameter it looks at the parameter's own formula, and not
#' at how the parameter enters the main one.
#' It misses a parameter that is multiplied by 0 for everyone left, so give
#' non-linear parameters priors.
#'
#' To compare fits, give them to one call of `kfold()`, or give each call the
#' same `folds` vector.
#' Folds made at random differ between calls, and [loo::loo_compare()] does not
#' warn about that.
#'
#' Refits run one after another, each with its chains in parallel as `cores`
#' says.
#' The refits cannot run in parallel through the `future` package, so
#' `future_args` stops with an error.
#' [brms::kfold_predict()] does not work with the result. Use the fits that
#' `save_fits = TRUE` keeps.
#'
#' @param x A fit from [epidist::epidist()].
#' @param ... More fits, for `kfold()`, and arguments for the refits, such as
#'   `chains`, `iter` and `cores`. `ndraws`, `draw_ids`, `re_formula`,
#'   `allow_new_levels` and `sample_new_levels` are for [brms::log_lik()].
#' @param K Number of folds.
#' @param Ksub The folds to evaluate, or `NULL` for all. One number gives that
#'   many folds at random. Use [as.array()] for a single fold.
#' @param folds How to make the folds. `NULL` splits people at random, or by
#'   `group` when it is given. `"stratified"` balances `group` over the folds
#'   and `"grouped"` keeps each `group` whole. `"loo"` leaves out one person at
#'   a time, with their whole `group` when it is given. A vector gives the fold
#'   of each person, in the order of the line list.
#' @param group Name of a variable in the data of the fit.
#' @param joint `FALSE` or `"obs"` for a value for each person, `TRUE` or
#'   `"fold"` for one for each fold, and `"group"` for one for each `group`
#'   within each fold.
#' @param compare Whether to compare the fits when there are several.
#' @param model_names Names for the fits, or `NULL` for those in the call.
#' @param save_fits Whether to keep the refits, in the element `fits`. It is a
#'   matrix with a row for each fold, and the `fit`, the people `omitted` from
#'   it and the people `predicted`.
#' @param loo The `loo` object of the fit, or `NULL` to work it out.
#' @param k_threshold Pareto k over which a person is left out in a refit.
#' @param check Whether to stop when `loo` is not of this fit.
#' @param future_args Not supported.
#' @return `kfold()` returns a `kfold` object, or a `loolist` with several
#'   fits. `reloo()` returns `loo` with new values for the people it left out.
#' @family epidisttree_model
#' @name epidisttree-kfold
NULL

#' @rdname epidisttree-kfold
#' @exportS3Method loo::kfold
kfold.epidist_fit <- function(x, ..., K = 10, Ksub = NULL, folds = NULL,
                              group = NULL, joint = FALSE, compare = TRUE,
                              model_names = NULL, save_fits = FALSE,
                              future_args = NULL) {
  if (!.edt_is_tree_fit(x)) {
    return(NextMethod())
  }
  .edt_check_refit_args(future_args, list(...), "kfold")
  people <- .edt_fit_people(x)
  # Every fit takes the folds of the first, so they can be compared.
  fold <- .edt_folds(x, people, K = K, folds = folds, group = group)
  used <- .edt_use_folds(fold, Ksub)
  joint <- .edt_joint(x, people, joint, group)
  one <- function(fit, ...) {
    if (!.edt_is_tree_fit(fit)) {
      cli_abort("{.fn kfold} compares only {.pkg epidisttree} fits here.")
    }
    return(.edt_kfold(fit, fold, used, joint, save_fits, ...))
  }
  calls <- .edt_call_names(substitute(list(x, ...)))
  return(.edt_each_fit(x, list(...), one, compare, model_names, calls))
}

#' @rdname epidisttree-kfold
#' @exportS3Method brms::reloo
reloo.epidist_fit <- function(x, loo = NULL, k_threshold = 0.7, check = TRUE,
                              future_args = NULL, ...) {
  if (!.edt_is_tree_fit(x)) {
    return(NextMethod())
  }
  .edt_check_refit_args(future_args, list(...), "reloo")
  people <- .edt_fit_people(x)
  loo <- loo %||% loo::loo(x)
  if (check && !identical(attr(loo, "yhash"), people$hash)) {
    .edt_abort_other_loo()
  }
  high <- which(loo::pareto_k_values(loo) > k_threshold)
  if (length(high) == 0) {
    cli_inform("No Pareto k is over {k_threshold}, so nothing is refitted.")
    return(loo)
  }
  # Identical people have the same value, so one refit serves them all.
  rows <- unique(people$row[high])
  counts <- lapply(rows, function(row) .edt_counts_without(x, row))
  refits <- .edt_refits(x, counts, as.list(rows), ...)
  given <- .edt_split_args(...)
  full <- .edt_row_log_lik(x, x$data$n, rows, given$log_lik)
  for (j in seq_along(rows)) {
    at <- which(people$row == rows[j])
    loo <- .edt_replace_loo(
      loo, at, refits[[j]]$log_lik[, 1], full[, j], refits[[j]]$chain
    )
  }
  # The weights are those of the approximation.
  loo$psis_object <- NULL
  return(.edt_loo_estimates(loo))
}

#' Stop for arguments that `kfold()` and `reloo()` do not take
#' @param future_args As given to the method.
#' @param dots The other arguments.
#' @param what The name of the function.
#' @return `NULL`, invisibly, or an error.
#' @keywords internal
.edt_check_refit_args <- function(future_args, dots, what) {
  if (!is.null(future_args)) {
    cli_abort(c(
      "{.fn {what}} does not take {.arg future_args} for this model.",
      i = "Refits run one after another. Use {.arg cores} to run the chains
      of each in parallel."
    ))
  }
  if ("newdata" %in% names(dots)) {
    cli_abort("{.fn {what}} does not take {.arg newdata} for this model.")
  }
  return(invisible(NULL))
}

#' The fold of each person
#' @param x A fit.
#' @param people Output of [.edt_fit_people()].
#' @param K,folds,group As in [epidisttree-kfold].
#' @return An integer for each person.
#' @keywords internal
.edt_folds <- function(x, people, K = 10, folds = NULL, group = NULL) {
  n_people <- length(people$row)
  if (is.numeric(folds)) {
    if (length(folds) != n_people) {
      cli_abort(
        "{.arg folds} needs a value for each person, one for each of the
        {n_people} in the line list."
      )
    }
    assert_integerish(folds, lower = 1, any.missing = FALSE)
    return(as.integer(folds))
  }
  assert_choice(folds, c("stratified", "grouped", "loo"), null.ok = TRUE)
  held <- .edt_person_group(x, people, group)
  if (is.null(folds) || folds == "loo") {
    if (!is.null(held)) {
      return(as.integer(factor(held)))
    }
    if (!is.null(folds)) {
      return(seq_len(n_people))
    }
  } else if (is.null(held)) {
    cli_abort("{.code folds = \"{folds}\"} needs a {.arg group}.")
  }
  assert_int(K, lower = 2, upper = n_people)
  made <- switch(folds %||% "random",
    random = loo::kfold_split_random(K, n_people),
    stratified = loo::kfold_split_stratified(K, held),
    grouped = loo::kfold_split_grouped(K, held)
  )
  return(as.integer(made))
}

#' The value of a variable for each person
#' @inheritParams .edt_folds
#' @return A vector with a value for each person, or `NULL` without a group.
#' @keywords internal
.edt_person_group <- function(x, people, group) {
  if (is.null(group)) {
    return(NULL)
  }
  assert_string(group)
  if (!group %in% names(x$data)) {
    cli_abort(c(
      "The fit has no variable {.val {group}} for {.arg group}.",
      i = "A fit keeps only the variables in its formula. Give {.arg folds} a
      vector to use another."
    ))
  }
  return(x$data[[group]][x$data$n > 0][people$row])
}

#' The folds to evaluate
#' @param fold The fold of each person.
#' @param Ksub As in [epidisttree-kfold].
#' @return The numbers of the folds.
#' @keywords internal
.edt_use_folds <- function(fold, Ksub) {
  every <- sort(unique(fold))
  if (is.null(Ksub)) {
    return(every)
  }
  if (length(Ksub) == 1 && is.null(dim(Ksub))) {
    assert_int(Ksub, lower = 1, upper = length(every))
    return(sort(every[sample.int(length(every), Ksub)]))
  }
  if (!all(Ksub %in% every)) {
    cli_abort("{.arg Ksub} has folds that no one is in.")
  }
  return(sort(unique(as.integer(Ksub))))
}

#' What the people of a fold share a value by
#' @inheritParams .edt_folds
#' @param joint As in [epidisttree-kfold].
#' @return A label for each person. People of a fold with the same label have
#'   one value.
#' @keywords internal
.edt_joint <- function(x, people, joint, group) {
  if (is.logical(joint)) joint <- if (joint) "fold" else "obs"
  assert_choice(joint, c("obs", "fold", "group"))
  n_people <- length(people$row)
  if (joint == "obs") {
    return(seq_len(n_people))
  }
  if (joint == "fold") {
    return(rep(1L, n_people))
  }
  held <- .edt_person_group(x, people, group)
  if (is.null(held)) {
    cli_abort("{.code joint = \"group\"} needs a {.arg group}.")
  }
  return(as.integer(factor(held)))
}

#' K-fold cross-validation of one fit
#' @param x A fit.
#' @param fold,used,joint Output of [.edt_folds()], [.edt_use_folds()] and
#'   [.edt_joint()].
#' @param save_fits Whether to keep the refits.
#' @param ... Arguments for the refits and [brms::log_lik()].
#' @return A `kfold` object.
#' @keywords internal
.edt_kfold <- function(x, fold, used, joint, save_fits, ...) {
  people <- .edt_fit_people(x)
  if (length(fold) != length(people$row)) {
    cli_abort("The fits are not of the same people, so they share no folds.")
  }
  omitted <- lapply(used, function(k) which(fold == k))
  counts <- lapply(omitted, function(i) .edt_counts_without(x, people$row[i]))
  rows <- lapply(omitted, function(i) sort(unique(people$row[i])))
  refits <- .edt_refits(x, counts, rows, ..., keep = save_fits)
  given <- .edt_split_args(...)
  every <- sort(unique(unlist(rows)))
  full <- .edt_row_log_lik(x, x$data$n, every, given$log_lik)
  parts <- lapply(seq_along(used), function(k) {
    i <- omitted[[k]]
    at <- match(people$row[i], rows[[k]])
    sets <- split(seq_along(i), joint[i])
    lpd <- function(ll) {
      return(vapply(sets, function(j) {
        return(.edt_log_mean_exp(rowSums(ll[, j, drop = FALSE])))
      }, numeric(1)))
    }
    return(data.frame(
      first = i[vapply(sets, `[`, integer(1), 1)],
      elpd = lpd(refits[[k]]$log_lik[, at, drop = FALSE]),
      lpd = lpd(full[, match(people$row[i], every), drop = FALSE])
    ))
  })
  parts <- do.call(rbind, parts)
  # Values are in the order of the line list, or of the folds when joint.
  if (!anyDuplicated(joint)) parts <- parts[order(parts$first), ]
  pointwise <- cbind(
    elpd_kfold = parts$elpd, p_kfold = parts$lpd - parts$elpd,
    kfoldic = -2 * parts$elpd
  )
  out <- structure(
    list(
      estimates = matrix(
        0, 3, 2,
        dimnames = list(colnames(pointwise), c("Estimate", "SE"))
      ),
      pointwise = pointwise
    ),
    class = c("kfold", "loo"), K = length(unique(fold)), Ksub = used,
    folds = fold,
    yhash = rlang::hash(list(people$hash, parts$first))
  )
  if (save_fits) {
    out$fits <- cbind(
      fit = lapply(refits, `[[`, "fit"), omitted = omitted,
      predicted = omitted
    )
  }
  return(.edt_loo_estimates(out))
}

#' Log of the mean of values given as logs
#' @param x A numeric vector.
#' @return A number.
#' @keywords internal
.edt_log_mean_exp <- function(x) {
  top <- max(x)
  if (is.infinite(top)) {
    return(top)
  }
  return(top + log(mean(exp(x - top))))
}

#' The counts of a fit's rows without some people
#' @param x A fit.
#' @param rows The row of each person to leave out, among those with people.
#' @return `n` for every row of the fit's data.
#' @keywords internal
.edt_counts_without <- function(x, rows) {
  n <- x$data$n
  counted <- which(n > 0)
  n[counted] <- n[counted] - tabulate(rows, length(counted))
  return(n)
}

#' Refit with other counts and predict people of some rows
#'
#' Refits with the same counts are the same, so they are done once.
#' @param x A fit.
#' @param counts A list with the `n` of every row for each refit.
#' @param rows A list with the rows to predict for each refit, among those with
#'   people in `x`.
#' @param ... Arguments for the refits and [brms::log_lik()].
#' @param keep Whether to return the refits.
#' @return A list for each refit with `log_lik`, a draw by row matrix of the
#'   log-likelihood of one person, the `chain` of each draw, and the `fit`.
#' @keywords internal
.edt_refits <- function(x, counts, rows, ..., keep = FALSE) {
  if (any(vapply(counts, sum, numeric(1)) == 0)) {
    cli_abort("A fold leaves out everyone, so there is nothing to fit.")
  }
  .edt_check_informed(x, counts)
  given <- .edt_split_args(...)
  # The same counts leave out the same people, so predict the same rows.
  key <- vapply(counts, rlang::hash, character(1))
  first <- which(!duplicated(key))
  out <- vector("list", length(first))
  names(out) <- key[first]
  for (k in first) {
    cli_inform("Refit {match(k, first)} of {length(first)}.")
    fit <- do.call(.edt_refit_counts, c(list(x, counts[[k]]), given$update))
    ll <- .edt_row_log_lik(fit, x$data$n, rows[[k]], given$log_lik)
    per_chain <- nrow(ll) / brms::nchains(fit)
    chain <- if (per_chain %% 1 == 0) {
      rep(seq_len(brms::nchains(fit)), each = per_chain)
    } else {
      rep(1L, nrow(ll))
    }
    out[[key[k]]] <- list(log_lik = ll, chain = chain, fit = if (keep) fit)
  }
  return(unname(out[key]))
}

#' Split arguments between the refit and the log-likelihood
#' @param ... Arguments. Fits are dropped.
#' @return A list with `update` and `log_lik`.
#' @keywords internal
.edt_split_args <- function(...) {
  dots <- Filter(function(a) !brms::is.brmsfit(a), list(...))
  for_ll <- names(dots) %in% c(
    "ndraws", "draw_ids", "re_formula", "allow_new_levels",
    "sample_new_levels"
  )
  return(list(update = dots[!for_ll], log_lik = dots[for_ll]))
}

#' Fit again with other counts
#'
#' The Stan data of the rows are those of the fit, as only their counts change.
#' @param x A fit.
#' @param n The count of each row of the fit's data.
#' @param ... Arguments for [stats::update()].
#' @return The refit.
#' @keywords internal
.edt_refit_counts <- function(x, n, ...) {
  rows <- x$data
  rows$n <- n
  out <- stats::update(x, newdata = rows, stanvars = x$stanvars, ...)
  # The people of the refit are not those of the fit.
  store <- as.list(x$family$edt_store)
  store$people <- NULL
  out$family$edt_store <- list2env(store, parent = emptyenv())
  return(out)
}

#' Log-likelihood of one person of each row
#' @param fit A fit, or a refit with other counts.
#' @param n The counts that say which rows hold people.
#' @param rows The rows to return, among those.
#' @param args Arguments for [brms::log_lik()].
#' @return A draw by row matrix.
#' @keywords internal
.edt_row_log_lik <- function(fit, n, rows, args) {
  counted <- which(n > 0)[rows]
  newdata <- fit$data
  newdata$n <- 0
  newdata$n[counted] <- 1
  ll <- do.call(brms::log_lik, c(list(fit, newdata = newdata), args))
  # The columns are in the order of the data.
  return(unname(ll[, rank(counted), drop = FALSE]))
}

#' Replace a person's values in a `loo` object by those of a refit
#' @param x A `loo` object.
#' @param at The people to replace, who are identical.
#' @param ll The log-likelihood of one of them in the refit.
#' @param full Their log-likelihood in the fit.
#' @param chain The chain of each draw of `ll`.
#' @return `x`, without new estimates.
#' @keywords internal
.edt_replace_loo <- function(x, at, ll, full, chain) {
  elpd <- .edt_log_mean_exp(ll)
  lik <- exp(ll - max(ll))
  n_eff <- length(ll) * suppressWarnings(
    loo::relative_eff(matrix(lik), chain_id = chain)
  )
  value <- c(
    elpd_loo = elpd,
    mcse_elpd_loo = stats::sd(lik) / mean(lik) / sqrt(n_eff),
    p_loo = .edt_log_mean_exp(full) - elpd, looic = -2 * elpd,
    influence_pareto_k = 0
  )
  for (col in intersect(names(value), colnames(x$pointwise))) {
    x$pointwise[at, col] <- value[[col]]
  }
  x$diagnostics$pareto_k[at] <- 0
  x$diagnostics$n_eff[at] <- n_eff
  return(x)
}

#' Stop when a refit leaves a coefficient with neither data nor a prior
#'
#' A coefficient with a flat prior needs data. It has them when its value
#' can be told from the predictor on the rows with people, together with the
#' intercept and the other coefficients with flat priors. The rows of a
#' parameter are those that can say something about it (see
#' [.edt_informed_rows()]).
#' @param x A fit.
#' @param counts A list with the `n` of every row for each refit.
#' @return `NULL`, invisibly, or an error that names the coefficients.
#' @keywords internal
.edt_check_informed <- function(x, counts) {
  linear <- .edt_flat_terms(x)
  if (length(linear) == 0) {
    return(invisible(NULL))
  }
  lost <- lapply(counts, function(n) {
    return(unlist(lapply(linear, function(term) {
      # Both with everyone and with those of a known pathway only, as
      # someone who may be on another pathway says little about this one.
      found <- lapply(c(FALSE, TRUE), function(known) {
        told <- function(n) {
          return(.edt_told_apart(
            term$x[.edt_informed_rows(x, n, term$par, known), , drop = FALSE]
          ))
        }
        return(setdiff(told(x$data$n), told(n)))
      })
      gone <- intersect(unlist(found), term$flat)
      return(if (length(gone) > 0) paste0(term$prefix, gone))
    })))
  })
  bad <- which(lengths(lost) > 0)
  if (length(bad) > 0) {
    coefs <- unique(unlist(lost))
    cli_abort(c(
      "{length(bad)} refit{?s} would leave out everyone with data on
      {.val {coefs}}.",
      x = "{cli::qty(coefs)}The refit would have no data on {?it/them}, and
      {?it has a flat prior/they have flat priors}.",
      i = "Set a prior on {cli::qty(coefs)}{?it/each of them}, or use folds
      that keep some of these people in every refit, for example with
      {.code folds = \"stratified\"}."
    ))
  }
  return(invisible(NULL))
}

#' The predictors with coefficients that have flat priors
#' @param x A fit.
#' @return A list with an element for each predictor: `x`, the columns for
#'   its intercept and those coefficients, their names `flat`, the parameter
#'   `par` it is of and the `prefix` of its coefficients in the fit.
#' @keywords internal
.edt_flat_terms <- function(x) {
  prior <- as.data.frame(x$prior)
  prior <- prior[prior$class == "b", ]
  sdata <- brms::standata(x)
  pars <- unique(prior[c("dpar", "nlpar")])
  out <- lapply(seq_len(nrow(pars)), function(i) {
    own <- prior[
      prior$dpar == pars$dpar[i] & prior$nlpar == pars$nlpar[i],
    ]
    named <- nzchar(own$coef)
    flat <- own$coef[
      named & !nzchar(own$prior) & !any(nzchar(own$prior[!named]))
    ]
    name <- paste0(pars$dpar[i], pars$nlpar[i])
    suffix <- if (nzchar(name)) paste0("_", name) else ""
    design <- cbind(
      sdata[[paste0("X", suffix)]], sdata[[paste0("Xs", suffix)]]
    )
    special <- setdiff(flat, colnames(design))
    columns <- lapply(stats::setNames(nm = special), function(coef) {
      return(.edt_special_column(x, coef, pars$dpar[i], pars$nlpar[i]))
    })
    prefix <- if (nzchar(name)) paste0(name, "_") else ""
    unknown <- special[vapply(columns, is.null, logical(1))]
    if (length(unknown) > 0) {
      unknown <- paste0(prefix, unknown)
      cli_abort(c(
        "Cannot tell whether each refit has data on {.val {unknown}}.",
        x = "{cli::qty(unknown)}{?It has a flat prior/They have flat priors},
        and the data of {?its term/their terms} cannot be read from the fit.",
        i = "Set a prior on {cli::qty(unknown)}{?it/each of them}."
      ))
    }
    design <- do.call(cbind, c(list(design), columns))
    keep <- intersect(colnames(design), c("Intercept", flat))
    if (length(intersect(keep, flat)) == 0) {
      return(NULL)
    }
    return(list(
      x = design[, keep, drop = FALSE], flat = flat,
      par = if (nzchar(name)) name else "mu",
      prefix = prefix
    ))
  })
  return(Filter(Negate(is.null), out))
}

#' What the coefficient of a special term is multiplied by on each row
#'
#' The Stan data do not have the terms of functions such as [brms::mo()] as
#' columns. This is how much the linear predictor changes when 1 is added to
#' the coefficient, with the other parameters at the first draw.
#' The value of a term such as [brms::me()] is itself estimated, so it is not
#' data and does not say whether the refit has any.
#' @param x A fit.
#' @param coef The name of the coefficient in the prior of the fit.
#' @param dpar,nlpar The parameter it is of, with `""` for the main one.
#' @return A vector with a value for each row, or `NULL` when it cannot be
#'   worked out from the data.
#' @keywords internal
.edt_special_column <- function(x, coef, dpar, nlpar) {
  own <- c(dpar, nlpar)[nzchar(c(dpar, nlpar))]
  name <- paste(c("bsp", own, coef), collapse = "_")
  drawn <- names(x$fit@sim$samples[[1]])
  if (!name %in% drawn) {
    return(NULL)
  }
  add_one <- function(fit, to) {
    fit$fit@sim$samples <- lapply(fit$fit@sim$samples, function(draws) {
      draws[to] <- lapply(draws[to], function(draw) draw + 1)
      return(draws)
    })
    return(fit)
  }
  # Estimated values of covariates that the fit did not keep are drawn in each
  # call, with a warning. One seed gives both predictors the same values.
  column <- function(fit, seed) {
    at <- lapply(list(add_one(fit, name), fit), function(of) {
      return(.edt_with_seed(seed, suppressWarnings(brms::posterior_linpred(
        of,
        draw_ids = 1,
        dpar = if (nzchar(dpar)) dpar, nlpar = if (nzchar(nlpar)) nlpar
      ))))
    })
    return(as.vector(at[[1]] - at[[2]]))
  }
  # The estimated values that it did keep.
  hidden <- grep("^(Xme|Ymi|Yl)_", drawn, value = TRUE)
  return(tryCatch(
    {
      out <- column(x, seed = 1)
      # The column of data is the same whatever the estimated values are.
      known <- length(out) == nrow(x$data) &&
        isTRUE(all.equal(out, column(add_one(x, hidden), seed = 2)))
      if (known) out
    },
    error = function(e) NULL
  ))
}

#' Run code with a seed and leave the user's random numbers as they were
#' @param seed A seed.
#' @param code Code to run.
#' @return The value of `code`.
#' @keywords internal
.edt_with_seed <- function(seed, code) {
  state <- globalenv()$.Random.seed
  on.exit(if (is.null(state)) {
    rm(".Random.seed", envir = globalenv())
  } else {
    assign(".Random.seed", state, envir = globalenv())
  })
  set.seed(seed)
  return(force(code))
}

#' The columns of a matrix whose coefficients its rows tell apart
#' @param x A matrix with column names.
#' @return The names of those columns.
#' @keywords internal
.edt_told_apart <- function(x) {
  x <- x[!duplicated(x), , drop = FALSE]
  if (nrow(x) == 0) {
    return(character(0))
  }
  # Columns on one scale, so the rank does not depend on their units.
  size <- sqrt(colSums(x^2))
  parts <- svd(sweep(x, 2, pmax(size, 1e-300), "/"), nv = ncol(x))
  used <- which(parts$d > max(dim(x)) * parts$d[1] * 1e-10)
  # A coefficient is told apart when it is all in the space of the rows.
  share <- rowSums(parts$v[, used, drop = FALSE]^2)
  return(colnames(x)[size > 0 & share > 1 - 1e-8])
}

#' The rows with something to say about a parameter
#'
#' For a parameter of a delay these are the rows of people with a record of
#' the event it ends in. With a covariate that follows the pathway they are
#' the rows of the pathways each person can be on. For the root curve they are
#' the days of the curves of the people.
#' @param x A fit.
#' @param n The count of each row.
#' @param par The parameter, or a parameter of a non-linear formula.
#' @param known Whether to use only people whose pathway is known.
#' @return Row numbers.
#' @keywords internal
.edt_informed_rows <- function(x, n, par, known) {
  rows <- x$data
  info <- .edt_family_info(x)
  home <- which(n > 0)
  if (par %in% .edt_curve_forms(x$formula)) {
    return(which(
      rows$edt_unit == 0 & rows$edt_curve %in% rows$edt_curve[home]
    ))
  }
  paths <- rows$edt_paths
  if (known) home <- home[bitwAnd(paths[home], paths[home] - 1L) == 0L]
  unit <- rows$edt_unit
  own <- home[match(unit, unit[home])]
  possible <- !is.na(own) &
    bitwAnd(paths[own], 2L^(rows$edt_pathway - 1L)) > 0L
  # Without rows for each pathway a person has only their own.
  possible[home] <- TRUE
  delay <- which(vapply(info$spec$delay, function(d) par %in% d, logical(1)))
  if (length(delay) > 0) {
    event <- match(info$delays$to[delay], info$structure$events)
    seen <- rows[paste0("edt_d", event)] != .edt_missing_date
    possible <- possible & rowSums(seen) > 0
  }
  return(which(possible))
}
