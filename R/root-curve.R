#' Check that a root curve goes with the curve root prior
#' @param root_curve `NULL` or a data frame.
#' @param primary The root prior.
#' @return `NULL`, called for its error.
#' @keywords internal
.edt_check_root_curve <- function(root_curve, primary) {
  assert_data_frame(root_curve, null.ok = TRUE)
  if (!is.null(root_curve) && primary != "curve") {
    cli_abort(
      "{.arg root_curve} replaces the curve of {.code primary = \"curve\"},
      so it needs that {.arg primary}."
    )
  }
  return(invisible(NULL))
}

#' A fixed root curve from an incidence curve
#'
#' @param curve A data frame with columns `date` and `incidence`, such as
#'   the median incidence by date from `epinowcast` or `EpiNow2`.
#' @param date_min,obs_date First and last day of the root window, as
#'   integers.
#' @return The log of the curve over the window, normalised over it.
#' @keywords internal
.edt_fixed_curve <- function(curve, date_min, obs_date) {
  assert_names(names(curve), must.include = c("date", "incidence"))
  assert_numeric(curve$incidence, any.missing = FALSE)
  days <- date_min:obs_date
  at <- match(days, as.integer(as.Date(curve$date)))
  if (anyNA(at)) {
    cli_abort(c(
      "The root curve must cover every day from {.arg date_min} to the
      latest {.arg obs_date}.",
      x = "It has no value on {sum(is.na(at))} of them."
    ))
  }
  inc <- curve$incidence[at]
  if (any(inc <= 0)) {
    cli_abort("The root curve must be positive on every day.")
  }
  return(log(inc) - log(sum(inc)))
}

#' Whether an `epidisttree` model has a smooth root curve
#' @param data An `epidist_tree_model`.
#' @return `TRUE` with `primary = "curve"`, and `FALSE` otherwise or for a
#'   fixed root curve.
#' @keywords internal
.edt_smooth_curve <- function(data) {
  return(
    identical(attr(data, "primary"), "curve") &&
      is.null(attr(data, "root_lq"))
  )
}

#' The formulas that make up the root curve
#' @param formula The model formula.
#' @return The names of the formulas in `pforms` that the curve uses. They
#'   are `lroot` and the parameters of a non-linear `lroot`.
#' @keywords internal
.edt_curve_forms <- function(formula) {
  return(c("lroot", .edt_nlpars(formula$pforms, "lroot")))
}

#' Put the values of variables into the formulas of a smooth root curve
#'
#' The curve's basis is built away from the user's environment, so a
#' variable such as `k` in `s(root_day, k = k)` would not be found there.
#' Numeric variables found in a formula's environment are replaced by
#' their values, other than those with the name of a parameter and those
#' `brms` looks up in `data2` (see [.edt_data2_names()]). As in R's own
#' formulas, a column of the data goes before a number of the same name,
#' except in a setting of a smooth (see [.edt_put_settings()]). The `y` and
#' `n` the model adds are not columns the user gave, so they do not.
#' @param formula The model formula.
#' @param data The `epidist_tree_model` the formula is for.
#' @return The model formula with those variables replaced.
#' @keywords internal
.edt_inline_curve_vars <- function(formula, data) {
  used <- .edt_curve_forms(formula)
  columns <- setdiff(names(data), c("y", "n"))
  formula$pforms[used] <- lapply(formula$pforms[used], function(f) {
    vals <- Filter(is.numeric, mget(
      setdiff(all.vars(f), c(used, "root_day", .edt_data2_names(f))),
      envir = environment(f), inherits = TRUE, ifnotfound = list(NULL)
    ))
    out <- .edt_put_settings(f, vals)
    vals <- vals[setdiff(names(vals), columns)]
    out <- stats::as.formula(do.call(substitute, list(out, vals)))
    # These say whether the formula is non-linear, among others.
    attributes(out) <- attributes(f)
    return(out)
  })
  return(formula)
}

#' The names in a formula that `brms` looks up in `data2`
#'
#' They are in the `cov` of `gr()` and `mm()`, and the matrix `M` of `car()`,
#' `sar()` and `fcor()`.
#' @param expr A formula or a part of one.
#' @return A character vector of names.
#' @keywords internal
.edt_data2_names <- function(expr) {
  if (!is.call(expr)) {
    return(character(0))
  }
  term <- deparse1(expr[[1]])
  found <- character(0)
  if (term %in% c("gr", "mm")) {
    found <- all.vars(expr$cov)
  } else if (term %in% c("car", "sar", "fcor")) {
    found <- all.vars(match.call(getExportedValue("brms", term), expr)$M)
  }
  inner <- lapply(as.list(expr)[-1], .edt_data2_names)
  return(unique(c(found, unlist(inner))))
}

#' Put values into the settings of the smooths of a formula
#'
#' The settings of `s()`, `t2()` and `gp()` are their named arguments other
#' than `by`, such as `k` and `m`. They are never read from the data.
#' @param expr A formula or a call in one.
#' @param vals A named list of values.
#' @return `expr` with the values in place of their names in the settings.
#' @keywords internal
.edt_put_settings <- function(expr, vals) {
  settings <- character(0)
  if (deparse1(expr[[1]]) %in% c("s", "t2", "gp")) {
    settings <- setdiff(names(expr), c("", "by"))
  }
  for (i in seq_along(expr)[-1]) {
    if (isTRUE(names(expr)[i] %in% settings)) {
      # `[[<-` would drop a setting of NULL.
      expr[i] <- list(do.call(substitute, list(expr[[i]], vals)))
    } else if (is.call(expr[[i]])) {
      expr[[i]] <- .edt_put_settings(expr[[i]], vals)
    }
  }
  return(expr)
}

#' The default formula of the root curve
#'
#' Eight basis functions, or one for each day of a shorter window, as a thin
#' plate spline cannot have more than there are days. There is no penalty, so
#' there is no standard deviation to estimate.
#' @param W The number of days in the root window.
#' @return The `lroot` formula.
#' @keywords internal
.edt_default_lroot <- function(W) {
  k <- min(8, W)
  return(stats::as.formula(bquote(lroot ~ s(root_day, k = .(k), fx = TRUE))))
}

#' Check that the root curve changes over its window
#'
#' Each curve is normalised over the window, so a formula that does not read
#' the day gives a flat curve whatever its terms are, and they have no effect
#' on the likelihood. `primary = "uniform"` is the same curve.
#' @param formula The model formula.
#' @return `NULL`, invisibly, or an error when neither the `lroot` formula
#'   nor one it uses reads `root_day`.
#' @keywords internal
.edt_check_curve_day <- function(formula) {
  forms <- formula$pforms[.edt_curve_forms(formula)]
  if (!"root_day" %in% unlist(lapply(forms, all.vars))) {
    shown <- deparse1(forms$lroot) # nolint: object_usage_linter
    cli_abort(c(
      "The root curve formula {.code {shown}} does not use {.var root_day}, so
      the curve is flat over the window.",
      i = "Add the day, for example
      {.code lroot ~ s(root_day, k = 8, fx = TRUE)}, or
      {.code lroot ~ s(root_day, k = 8, fx = TRUE, by = group)} for a curve per
      group.",
      "*" = "For a flat curve, use {.code primary = \"uniform\"} in
      {.fn as_epidist_tree_model} or {.fn as_epidist_tree_latent_model}."
    ))
  }
  return(invisible(NULL))
}

#' Default priors of the root curve
#'
#' Each curve is normalised over its window, so its level has no effect and
#' its intercept is fixed at zero. Smooths get the default prior on their
#' standard deviation. `brms` rejects a prior on a class the model lacks,
#' so each is set only when the `lroot` formula has it. A non-linear curve
#' has none, as only the user knows what its parameters are.
#' @param formula The model formula.
#' @param sds Prior on the smooths' standard deviation.
#' @return A list of `brmsprior` objects.
#' @keywords internal
.edt_curve_priors <- function(formula, sds) {
  f <- formula$pforms$lroot
  # A prior asked for without a formula, as epidist_model_prior() allows,
  # is for the default curve. Its priors do not depend on its basis.
  if (is.null(f)) {
    f <- .edt_default_lroot(Inf)
  }
  out <- list()
  if (isTRUE(attr(f, "nl"))) {
    return(out)
  }
  if (attr(stats::terms(f), "intercept") == 1L) {
    out <- c(out, list(
      brms::prior_string("constant(0)", class = "Intercept", dpar = "lroot")
    ))
  }
  if (.edt_has_penalty(f)) {
    out <- c(out, list(
      brms::prior_string(sds, class = "sds", dpar = "lroot")
    ))
  }
  return(out)
}

#' Whether a root curve has a smooth whose standard deviation is estimated
#' @param f The `lroot` formula.
#' @return `FALSE` when it has no smooth, or when each has `fx = TRUE`.
#' @keywords internal
.edt_has_penalty <- function(f) {
  sm <- .edt_formula_parts(f)$sm
  if (is.null(sm)) {
    return(FALSE)
  }
  smooths <- list(s = brms::s, t2 = brms::t2)
  penalised <- vapply(attr(stats::terms(sm), "term.labels"), function(term) {
    spec <- eval(str2lang(term), smooths, environment(f))
    return(!isTRUE(spec$fixed))
  }, logical(1))
  return(any(penalised))
}

#' Priors on how fast each term of the root curve grows
#'
#' The columns of a term that follows the day have one joint normal prior,
#' for the growth per day of the log curve they make (see
#' [.edt_growth_sd()]). It is written as a normal prior on each coefficient
#' given those before it in the term, so `brms` lists every one of them and a
#' user can replace any. The others keep theirs, given the one replaced.
#' Without a prior the posterior is improper when every root can be on the
#' first day of the window, or on the last, as the likelihood then does not
#' fall to zero as growth gets steeper.
#'
#' Each prior reads its numbers from the Stan data by the name of the
#' coefficient. `update()` rebuilds those data, so the prior stays right when
#' the columns change.
#'
#' A column that does not follow the day only moves the level of a curve,
#' which normalising removes, and one that the columns before it in the term
#' already give adds no new curve. Each is fixed at zero, as the intercept is,
#' since it has no effect on the likelihood.
#'
#' Terms `brms` does not build as columns, such as `mo()` and non-linear
#' formulas, get no prior here, nor do the columns of `decomp = "QR"`, whose
#' coefficients are not those of the terms.
#' @inheritParams .edt_stan_lq
#' @return A list of `brmsprior` objects, empty when `data` have no rows for
#'   the days of the window.
#' @keywords internal
.edt_growth_priors <- function(data, formula) {
  growth_sd <- .edt_growth_sd(data, formula)
  on <- attr(growth_sd, "on")
  coefs <- names(growth_sd)
  means <- vapply(coefs, function(coef) {
    if (on[[coef]]$first) {
      return("0")
    }
    return(sprintf(
      "dot_product(%s, %s)", .edt_growth_name(coef, "on"), on[[coef]]$vector
    ))
  }, character(1))
  priors <- ifelse(
    attr(growth_sd, "follows"),
    sprintf("normal(%s, %s)", means, .edt_growth_name(coefs)),
    "constant(0)"
  )
  return(lapply(seq_along(priors), function(i) {
    return(brms::prior_string(
      priors[i],
      class = "b", coef = coefs[i], dpar = "lroot"
    ))
  }))
}

#' Whether a prior covers every term of the root curve
#' @param prior A `brmsprior`, or `NULL` for none.
#' @return `TRUE` when it has a prior on `class = "b"` of `lroot` that names
#'   no term.
#' @keywords internal
.edt_whole_prior <- function(prior) {
  return(!is.null(prior) && any(
    prior$dpar == "lroot" & prior$class == "b" & !nzchar(prior$coef) &
      nzchar(prior$prior)
  ))
}

#' Say when a prior on every root curve term does not reach them all
#'
#' `brms` uses the prior of a term over one for the whole class, so the
#' priors of [.edt_growth_priors()] stay when the user sets `class = "b"`
#' for `lroot` without naming a term. A special prior for the whole class,
#' such as `horseshoe()`, cannot be used with them.
#' @param prior The prior of the fit, or `NULL` when it is not known.
#' @return `NULL`, called for its message, which has the class
#'   `epidisttree_growth_prior`, or an error for a special prior.
#' @keywords internal
.edt_inform_whole_prior <- function(prior) {
  own <- prior[prior$dpar == "lroot" & prior$class == "b", ]
  kept <- own$coef[own$source == "model" & nzchar(own$coef)]
  whole <- own$prior[!nzchar(own$coef) & nzchar(own$prior)]
  if (length(kept) == 0 || length(whole) == 0) {
    return(invisible(NULL))
  }
  if (any(grepl("^(horseshoe|R2D2)\\(", whole))) {
    blank <- sprintf(
      "set_prior(\"\", class = \"b\", coef = c(%s), dpar = \"lroot\")",
      paste0("\"", kept, "\"", collapse = ", ")
    )
    cli_abort(c(
      "{.code {whole}} on {.code lroot} cannot be used with the default priors
      of its terms.",
      i = "Remove those by adding this to {.arg prior}:",
      " " = "{.code {blank}}"
    ))
  }
  cli_inform(c(
    "The prior on {.code class = \"b\"} of {.code lroot} does not change the
    default prior of {.val {kept}}.",
    i = "Name each in {.arg coef} to change it."
  ), class = "epidisttree_growth_prior")
  return(invisible(NULL))
}

#' Means and standard deviations of the root curve's growth priors
#'
#' They are those of the joint prior of [.edt_growth_chain()], scaled so that
#' the standard deviation of the curve's growth on its steepest day is
#' `lroot_growth` of [.edt_priors()], however many columns there are. With a
#' curve per group it is that of the steepest curve.
#' @inheritParams .edt_stan_lq
#' @return The standard deviation of each coefficient given those before it in
#'   its term, named by coefficient. A column with no prior of its own only
#'   needs it if it had one in the data of a fit being updated. The attribute
#'   `follows` says which columns have a prior. The attribute `on` is a list
#'   named by coefficient, for the mean of each. It says whether it is the
#'   `first` of its term, whose mean is zero, and has the name of the `brms`
#'   vector of coefficients, `vector`, its length in Stan, `size`, and the
#'   `weights` on it that give the mean.
#' @keywords internal
.edt_growth_sd <- function(data, formula) {
  f <- formula$pforms$lroot
  if (is.null(f) || is.null(data[["n"]]) || !any(data$n == 0) ||
    identical(attr(f, "decomp"), "QR") || isTRUE(attr(f, "nl"))) {
    return(structure(numeric(0), follows = logical(0), on = list()))
  }
  sdata <- brms::make_standata(.edt_growth_formula(formula), data = data)
  # The columns of each term, among those of X or of the smooths.
  linear <- attr(sdata$X, "assign")
  smooths <- attr(sdata$Xs, "smcols")
  of_smooth <- rep(seq_along(smooths), lengths(smooths))
  term <- c(
    paste("b", linear),
    paste("bs", of_smooth, recycle0 = TRUE)[match(
      seq_along(of_smooth), unlist(smooths)
    )]
  )
  x <- cbind(sdata$X, sdata$Xs)
  # brms leaves the intercept out of `b_lroot` when it centres the columns.
  level <- colnames(x) == "Intercept"
  centred <- any(level) && !isFALSE(attr(f, "center"))
  in_bs <- seq_along(term) > length(linear)
  in_b <- !in_bs & !(level & centred)
  days <- .edt_window_grid(data)
  chain <- .edt_growth_chain(
    .edt_growth_changes(x, days), term, nrow(days)
  )
  # Written for every column, as the ones before it can go in an update.
  on <- lapply(which(!level), function(j) {
    return(list(
      first = !duplicated(term)[j],
      vector = if (in_bs[j]) "bs_lroot" else "b_lroot",
      size = if (in_bs[j]) {
        "Ks_lroot"
      } else if (centred) {
        "K_lroot - 1"
      } else {
        "K_lroot"
      },
      weights = as.array(unname(chain$on[j, if (in_bs[j]) in_bs else in_b]))
    ))
  })
  names(on) <- colnames(x)[!level]
  return(structure(
    .edt_priors()$lroot_growth * chain$sd[!level],
    names = colnames(x)[!level], follows = chain$follows[!level], on = on
  ))
}

#' The joint growth prior as a chain of normal priors
#'
#' Independent normal priors, each scaled by its column's largest change from
#' day to day, give the growth of a term a covariance. The prior here has the
#' average of that covariance and the same one with the days of each curve
#' reversed, so it is the same when `mgcv` returns the basis of a smooth in
#' reverse day order. Where the term cannot make the reversed curves, their
#' projection onto those it can is used. All terms are scaled by one number so
#' that growth on the steepest day has a standard deviation of one.
#'
#' The prior of a coefficient given those before it in the term is normal,
#' with a mean that is a weighted sum of them. The weights and standard
#' deviations are read from the Cholesky factor of the covariance. A column
#' that is a sum of those before it, up to a constant, is left out.
#' @param changes Output of [.edt_growth_changes()].
#' @param term A label for each column that says which term it is of.
#' @param curves Number of root curves, whose rows alternate in `changes`.
#' @return A list of `sd`, a standard deviation for each column, `on`, a matrix
#'   with a row of weights for each, and `follows`, whether each is kept.
#' @keywords internal
.edt_growth_chain <- function(changes, term, curves = 1) {
  p <- ncol(changes)
  back <- matrix(seq_len(nrow(changes)), nrow = curves)
  back <- as.vector(back[, rev(seq_len(ncol(back)))])
  on <- matrix(0, p, p)
  sds <- rep(1, p)
  follows <- logical(p)
  total <- numeric(nrow(changes))
  size <- pmax(apply(abs(changes), 2, max, 0), 0)
  for (at in split(seq_len(p), factor(term, unique(term)))) {
    at <- at[size[at] > 0]
    unit <- sweep(changes[, at, drop = FALSE], 2, size[at], "/")
    fit <- qr(unit)
    # LINPACK moves a column that depends on those before it to the end.
    kept <- sort(fit$pivot[seq_len(fit$rank)])
    if (length(kept) == 0) {
      next
    }
    fit <- qr(unit[, kept, drop = FALSE])
    at <- at[kept]
    half <- cbind(qr.coef(fit, unit), qr.coef(fit, unit[back, , drop = FALSE]))
    root <- t(chol(tcrossprod(half) / 2))
    spread <- rowSums((unit[, kept, drop = FALSE] %*% root)^2)
    given <- diag(length(at)) - forwardsolve(root, diag(length(at))) *
      diag(root)
    # Back to the scale of each column.
    on[at, at] <- given * outer(1 / size[at], size[at])
    sds[at] <- diag(root) / size[at]
    follows[at] <- TRUE
    total <- total + spread
  }
  other <- !follows & size > 0
  sds[other] <- 1 / size[other]
  on[upper.tri(on, diag = TRUE)] <- 0
  return(list(sd = sds / sqrt(max(total, 1)), on = on, follows = follows))
}

#' The terms of the root curve whose coefficients get a growth prior
#'
#' These are its population-level terms and the smooths. The others, such as
#' group effects, have no such coefficients, and may need `data2`, which a
#' model's priors are set without.
#' @inheritParams .edt_stan_lq
#' @return A formula of those terms for the counts `n`.
#' @keywords internal
.edt_growth_formula <- function(formula) {
  bterms <- brms::brmsterms(formula)$dpars$lroot
  out <- stats::reformulate("1", response = "n")
  out[[3]] <- bterms$fe[[2]]
  if (!is.null(bterms$sm)) {
    out[[3]] <- call("+", out[[3]], bterms$sm[[2]])
  }
  environment(out) <- environment(bterms$fe)
  return(brms::bf(out))
}

#' Change of each column from day to day of the root window
#' @param x A matrix with a row for each row of the data.
#' @param days Output of [.edt_window_grid()].
#' @return A matrix with a row for each pair of days next to each other in a
#'   curve, and the columns of `x`. A column that only changes by rounding
#'   has zeros.
#' @keywords internal
.edt_growth_changes <- function(x, days) {
  last <- ncol(days)
  out <- x[days[, -1], , drop = FALSE] - x[days[, -last], , drop = FALSE]
  for (j in seq_len(ncol(x))) {
    if (max(abs(out[, j]), 0) <= 1e-10 * max(abs(x[days, j]))) out[, j] <- 0
  }
  return(out)
}

#' Name of a growth prior's numbers in the Stan data
#'
#' A Stan name can only have letters, digits and `_`, so any other character
#' becomes its Unicode code point between `_u` and `_`. An underscore is kept
#' unless it could be read as part of a code or ends the name, so two terms
#' never share a name, and the name of a term depends on that term alone.
#' @param coef Names of coefficients of `lroot`.
#' @param what `"sd"` for the standard deviation, or `"on"` for the weights on
#'   the coefficients before it.
#' @return A Stan name for each.
#' @keywords internal
.edt_growth_name <- function(coef, what = "sd") {
  coef <- gsub("_(?=u|$)", "_u5f_", enc2utf8(coef), perl = TRUE)
  return(vapply(coef, function(x) {
    chars <- strsplit(x, "", fixed = TRUE)[[1]]
    other <- !chars %in% c(letters, LETTERS, 0:9, "_")
    chars[other] <- sprintf("_u%x_", utf8ToInt(paste(
      chars[other],
      collapse = ""
    )))
    return(paste0("edt_growth_", what, "_", paste(chars, collapse = "")))
  }, character(1), USE.NAMES = FALSE))
}

#' Stop when new data give the root curve terms with no prior
#'
#' `update()` keeps the priors of the fit, so a term for a level that the
#' fit did not have would have a flat prior. A new fit gives it ours.
#' @inheritParams .edt_stan_lq
#' @param store The store of the fit's family, with the names of its terms in
#'   `growth_terms` and its prior in `prior`.
#' @param prior The prior given to `update()` joined to that of the fit (see
#'   [.edt_keep_priors()]), or `NULL` for none.
#' @return `NULL`, invisibly, or an error naming the terms.
#' @keywords internal
.edt_check_new_terms <- function(data, formula, store, prior) {
  # Without our default priors the fit's own terms are flat too.
  bare <- !"model" %in% store$prior$source
  if (is.null(store$growth_terms) || bare || .edt_whole_prior(store$prior) ||
    .edt_whole_prior(prior)) {
    return(invisible(NULL))
  }
  own <- prior$coef[prior$dpar == "lroot" & prior$class == "b"]
  added <- setdiff(
    names(.edt_growth_sd(data, formula)), c(store$growth_terms, own)
  )
  if (length(added) > 0) {
    cli_abort(c(
      "{.arg newdata} gives the root curve terms the fit did not have, so
      they have no prior: {.val {added}}.",
      i = "Fit the new data with {.fn epidist::epidist}."
    ))
  }
  return(invisible(NULL))
}

#' Which rows hold the days of the root window
#'
#' They hold no individuals and belong to none (see [.edt_window_rows()]).
#' New data for a prediction may have no `edt_unit`.
#' @param data Rows of an `epidist_tree_model`, or new data with `n`.
#' @return A logical vector over the rows.
#' @keywords internal
.edt_in_window <- function(data) {
  in_window <- data$n == 0
  if (!is.null(data[["edt_unit"]])) {
    in_window <- in_window & data[["edt_unit"]] == 0
  }
  return(in_window)
}

#' The rows that hold the days of each root curve
#' @param data The rows of a model with [.edt_window_rows()].
#' @return A matrix of row numbers with a row for each curve and a column for
#'   each day of the window, in order.
#' @keywords internal
.edt_window_grid <- function(data) {
  rows <- which(.edt_in_window(data))
  rows <- rows[order(data$edt_curve[rows], data$root_day[rows])]
  n_c <- length(unique(data$edt_curve[rows]))
  return(matrix(rows, nrow = n_c, byrow = TRUE))
}

#' The root curve as Stan code
#'
#' The log root curves `edt_lq`, one column per curve, each normalised over
#' the root window, are computed once per log density evaluation and passed
#' to every slice of the likelihood, so they work with `reduce_sum`
#' threading. A fixed curve is data. A curve with a formula is the `lroot`
#' predictor on the rows that hold the days of the window, computed by the
#' code `brms` writes for it (see [.edt_lroot_code()]), so the `lroot` formula
#' can use `brms` terms. Its intercept is fixed at zero, as normalising
#' removes it.
#' @param data An `epidist_tree_model` after
#'   [epidist::epidist_transform_data()].
#' @param formula The model formula.
#' @param family The model family.
#' @param data2 The `data2` given to [brms::brm()], or `NULL`.
#' @return A `stanvars` object.
#' @keywords internal
.edt_stan_lq <- function(data, formula, family, data2 = NULL) {
  W <- attr(data, "edt_W")
  sv <- brms::stanvar(x = W, name = "edt_W", scode = "int edt_W;")
  if (!.edt_smooth_curve(data)) {
    return(sv + brms::stanvar(
      x = matrix(attr(data, "root_lq"), ncol = 1L), name = "edt_lq",
      scode = "matrix[edt_W, 1] edt_lq;", pll_args = "data matrix edt_lq"
    ))
  }
  grid_rows <- .edt_window_grid(data)
  n_c <- nrow(grid_rows)
  lroot <- .edt_lroot_code(
    brms::make_stancode(
      formula,
      data = data, family = family, data2 = data2
    ),
    .edt_curve_forms(formula)
  )
  code <- paste0(
    "  matrix[edt_W, edt_C] edt_lq;\n  {\n",
    "    int edt_NW = edt_C * edt_W;\n",
    "    array[edt_NW] int edt_rows = to_array_1d(edt_grid);\n",
    paste0("    ", lroot, collapse = "\n"),
    "\n    for (c in 1:edt_C) {\n",
    "      edt_lq[:, c] = log_softmax(\n",
    "        edt_lroot[((c - 1) * edt_W + 1):(c * edt_W)]\n",
    "      );\n",
    "    }\n  }"
  )
  growth_sd <- .edt_growth_sd(data, formula)
  for (coef in names(growth_sd)) {
    name <- .edt_growth_name(coef)
    sv <- sv + brms::stanvar(
      x = growth_sd[[coef]], name = name, scode = paste0("real ", name, ";")
    )
  }
  on <- attr(growth_sd, "on")
  for (coef in names(on)) {
    name <- .edt_growth_name(coef, "on")
    sv <- sv + brms::stanvar(
      x = on[[coef]]$weights, name = name,
      scode = sprintf("vector[%s] %s;", on[[coef]]$size, name)
    )
  }
  store <- formula$family$edt_store
  if (is.environment(store)) {
    store$growth_terms <- names(growth_sd)
  }
  return(sv +
    brms::stanvar(x = n_c, name = "edt_C", scode = "int edt_C;") +
    .edt_int_array_stanvar(
      grid_rows, "edt_grid", "edt_C, edt_W", list(edt_C = n_c, edt_W = W)
    ) +
    brms::stanvar(
      block = "tparameters", position = "end", scode = code,
      pll_args = "matrix edt_lq"
    ))
}

#' The Stan code `brms` writes for the root curve's predictor
#'
#' `brms` computes the `lroot` predictor for every row in its model block,
#' where the likelihood cannot read it under `reduce_sum`. The statements
#' that build it are taken from that block and run again on the rows that
#' hold the days of the window, `edt_rows`. They are the predictor's
#' declaration and its terms, the terms added row by row, and the Gaussian
#' process predictions they use. A non-linear curve also takes these for each
#' of its parameters, then the statements that combine them. Each data
#' object with a row per row of the data is indexed by `edt_rows`, so the
#' statements are evaluated for every day of the root window and not for every
#' row of the data. `brms` code that is not recognised stops with an error.
#'
#' `brms` adds the Gaussian process of a group to the rows of the data in that
#' group. Those statements are run on every row, and the days of the window
#' are then read from the result.
#' @param code The model's Stan code, from [brms::make_stancode()] without
#'   threading.
#' @param forms Output of [.edt_curve_forms()].
#' @return Lines of Stan code that set `edt_lroot`, the predictor on the rows
#'   `edt_rows`, of which there are `edt_NW`.
#' @keywords internal
.edt_lroot_code <- function(code, forms = "lroot") {
  code_lines <- strsplit(code, "\n", fixed = TRUE)[[1]]
  first <- grep("^model \\{", code_lines)
  last <- c(
    grep("^generated quantities \\{", code_lines), length(code_lines) + 1L
  )
  stmts <- trimws(code_lines[seq(first, last[last > first][1] - 1L)])
  # brms calls the predictor of a non-linear parameter `nlp_` and its name.
  preds <- ifelse(forms == "lroot", "lroot", paste0("nlp_", forms))
  # nolint start: nonportable_path_linter.
  any_pred <- paste0("(", paste(preds, collapse = "|"), ")")
  gp_name <- sprintf("(rgp|gp_pred)_(%s)_", paste(forms, collapse = "|"))
  gp <- grepl(
    # The length of a group's process is indexed, as in `Nsubgp_lroot_1[2]`.
    sprintf("^vector\\[\\w+(\\[[0-9]+\\])?\\] %s[0-9_]+ =", gp_name),
    stmts,
    perl = TRUE
  )
  decl <- grepl(sprintf(
    "^vector\\[N\\] %s( = rep_vector\\(0\\.0, N\\))?;$", any_pred
  ), stmts)
  add <- grepl(sprintf("^%s \\+= ", any_pred), stmts)
  # brms adds the Gaussian process of a group to its rows of the data.
  by_group <- grepl(sprintf("^%s\\[Igp_\\w+\\] \\+= ", any_pred), stmts)
  by_row <- grepl(sprintf("^%s\\[n\\] \\+= ", any_pred), stmts)
  # The value of a non-linear predictor, set after those it uses.
  nl <- length(forms) > 1L &
    grepl(sprintf("^%s(\\[n\\])? = ", any_pred), stmts)
  nl_row <- nl & grepl("^\\w+\\[n\\]", stmts)
  # nolint end
  used <- gp | decl | add | by_group | by_row | nl
  # Other parameters may read those of a non-linear curve.
  other <- !used & !grepl("_lp[dm]f\\(", stmts) & !startsWith(stmts, "//") &
    (grepl("\\blroot\\b|_lroot_", stmts, perl = TRUE) |
      grepl(sprintf("^%s\\b", any_pred), stmts, perl = TRUE))
  if (sum(decl) != length(preds) || any(other)) {
    .edt_lroot_abort(c(i = "Its Stan code is {.code {stmts[other][1]}}."))
  }
  # The sparse matrix is stored by row of the data, so it cannot be indexed.
  if (any(grepl("csr_matrix_times_vector(", stmts[add], fixed = TRUE))) {
    .edt_lroot_abort(c(i = "Leave out {.code sparse = TRUE}."))
  }
  # Data with a row per row of the data, as brms declares it.
  by_n <- regmatches(code_lines[seq_len(first)], regexec(
    "^\\s*(matrix\\[N,|vector\\[N\\]|array\\[N\\])[^;]*\\s(\\w+);",
    code_lines[seq_len(first)]
  ))
  by_n <- unique(vapply(Filter(length, by_n), `[`, character(1), 3L))
  # A Gaussian process can also have a value for each row.
  # nolint next: nonportable_path_linter.
  gp_n <- grep("^vector\\[N\\] gp_pred_", stmts[gp], value = TRUE)
  by_n <- c(by_n, sub("^vector\\[N\\] (\\w+) = .*", "\\1", gp_n))
  sub_rows <- function(x, pattern, replacement) {
    for (name in by_n) {
      x <- gsub(
        sprintf(pattern, name), sprintf(replacement, name), x,
        perl = TRUE
      )
    }
    return(x)
  }
  on_window <- stmts
  is_whole <- add | (nl & !nl_row)
  is_row <- by_row | nl_row
  on_window[is_whole] <- sub_rows(
    stmts[is_whole], "\\b%s\\b(?!\\[)", "%s[edt_rows]"
  )
  on_window[is_row] <- sub_rows(
    stmts[is_row], "\\b%s\\[n\\]", "%s[edt_rows[n]]"
  )
  whole <- on_window[is_whole]
  rowwise <- on_window[is_row]
  # A row-sized object indexed in any other way would not be on the window
  # rows.
  left <- vapply(by_n, function(name) {
    in_whole <- grepl(
      sprintf("\\b%s\\[(?!edt_rows\\])", name), whole,
      perl = TRUE
    )
    in_rows <- grepl(
      sprintf("\\b%s\\b(?!\\[edt_rows\\[n\\]\\])", name), rowwise,
      perl = TRUE
    )
    return(any(in_whole) || any(in_rows))
  }, logical(1))
  if (any(left)) {
    .edt_lroot_abort(c(
      i = "It indexes {.code {by_n[left][1]}} in a way epidisttree does not
           know."
    ))
  }
  # Each row by row statement gets a loop, except the terms added to the
  # predictors, which share one.
  loop <- function(x) c("for (n in 1:edt_NW) {", paste0("  ", x), "}")
  out <- c(
    stmts[gp], gsub("\\bN\\b", "edt_NW", stmts[decl], perl = TRUE),
    on_window[add], unlist(lapply(preds, function(pred) {
      own <- stmts[by_group & startsWith(stmts, paste0(pred, "["))]
      if (length(own) == 0) {
        return(NULL)
      }
      # Run on every row of the data, then read on the days of the window.
      all_rows <- paste0("edt_by_", pred)
      return(c(
        sprintf("vector[N] %s = rep_vector(0.0, N);", all_rows),
        paste0(all_rows, substring(own, nchar(pred) + 1L)),
        sprintf("%s += %s[edt_rows];", pred, all_rows)
      ))
    })),
    if (any(by_row)) loop(on_window[by_row]),
    unlist(lapply(which(nl), function(i) {
      return(if (nl_row[i]) loop(on_window[i]) else on_window[i])
    }))
  )
  out <- gsub(
    sprintf("\\b%s\\b", any_pred), "edt_\\1", out,
    perl = TRUE
  )
  # nolint next: nonportable_path_linter.
  out <- gsub(sprintf("\\b%s", gp_name), "edt_\\1_\\2_", out, perl = TRUE)
  return(out)
}

#' The `brms` version the root curve's code is read from in the tests
#' @return A version string.
#' @keywords internal
.edt_brms_tested <- function() {
  return("2.24.1")
}

#' Stop when the root curve's `brms` code is not in a known form
#'
#' The curve's predictor is read from the Stan code `brms` writes (see
#' [.edt_lroot_code()]), so a `brms` release that writes it another way
#' stops here, naming the version, rather than giving a wrong curve.
#' @param detail Named lines for [cli::cli_abort()] on what was found.
#' @param envir The environment `detail` is evaluated in.
#' @keywords internal
.edt_lroot_abort <- function(detail, envir = parent.frame()) {
  versions <- sprintf(
    "tested with {.pkg brms} %s. This is {.pkg brms} %s.",
    .edt_brms_tested(), as.character(utils::packageVersion("brms"))
  )
  cli_abort(c(
    "The root curve's {.code lroot} formula has a term epidisttree cannot
     evaluate on the days of the root window.",
    detail,
    "*" = paste(
      "epidisttree reads the curve from the Stan code {.pkg brms} writes,",
      versions
    ),
    ">" = "Please report this, with the formula, at
           {.url https://github.com/epinowcast/epidisttree/issues}."
  ), call = NULL, .envir = envir)
  return(invisible(NULL))
}

#' Rows that hold the days of the root window
#'
#' One block of rows per root curve (`edt_curve`), each with one row per day
#' of the root window, `root_day` from `0` and a weight `n` of zero, so they
#' add nothing to the likelihood. `brms` evaluates the curve `lroot` on
#' these rows. Every other column is copied from the first row of the
#' curve, so the rows fall in its stratum and pathway and carry the values
#' the curve's formula reads.
#' @param data Rows of an `epidist_tree_model`, with `edt_curve`.
#' @param W Number of days in the root window.
#' @return A data frame with `W` rows per curve and the columns of `data`.
#' @keywords internal
.edt_window_rows <- function(data, W) {
  curves <- sort(unique(data$edt_curve))
  first <- match(curves, data$edt_curve)
  out <- data[rep(first, each = W), , drop = FALSE]
  out$root_day <- rep(seq_len(W) - 1L, length(curves))
  out$n <- 0
  # A row stands for its day, so the window starts `root_day` days before it.
  out$edt_tref <- -out$root_day
  if (!is.null(out[["edt_unit"]])) out$edt_unit <- 0L
  rownames(out) <- NULL
  return(out)
}

#' Add the rows of the root window to those of individuals
#'
#' The day of an individual's row is not used in the likelihood, but `brms`
#' builds the terms of the curve, and `mgcv` scales a smooth, from every row.
#' So these days are spread evenly over the window. The terms, and with them
#' the growth prior, then hardly depend on the number of individuals. The
#' days are set once identical rows are merged, as they would keep them apart.
#' @inheritParams .edt_window_rows
#' @return `data` with `root_day` set and the rows of [.edt_window_rows()].
#' @keywords internal
.edt_add_window_rows <- function(data, W) {
  n <- nrow(data)
  data$root_day <- as.integer((seq_len(n) - 0.5) * W / n)
  return(rbind(data, .edt_window_rows(data, W)))
}

#' Variables the root curve's formula reads other than the day
#'
#' @param formula The model formula.
#' @param data The rows the variables are looked up in.
#' @return The names of the columns of `data` that the `lroot` formula, or
#'   that of a parameter it uses, reads, other than `root_day`.
#' @keywords internal
.edt_curve_vars <- function(formula, data) {
  if (is.null(formula$pforms$lroot)) {
    return(character(0))
  }
  used <- .edt_curve_forms(formula)
  vars <- unique(unlist(lapply(formula$pforms[used], all.vars)))
  return(intersect(setdiff(vars, c(used, "root_day")), names(data)))
}

#' The root curve of each row
#'
#' Rows that share the values the curve's formula reads, other than the
#' day, share one curve over the root window.
#' @param data Rows of an `epidist_tree_model`.
#' @param vars Output of [.edt_curve_vars()].
#' @return An integer vector numbering each row's curve from 1.
#' @keywords internal
.edt_curve_groups <- function(data, vars) {
  if (length(vars) == 0) {
    return(rep(1L, nrow(data)))
  }
  key <- .edt_key(vars, data)
  return(match(key, unique(key)))
}
