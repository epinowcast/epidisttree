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

#' Whether a `epidisttree` model has a smooth root curve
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

#' Put the values of variables into the formula of a smooth root curve
#'
#' The curve's basis is built away from the user's environment, so a
#' variable such as `k` in `s(root_day, k = k)` would not be found there.
#' Numeric variables found in the formula's environment are replaced by
#' their values.
#' @param f The `lroot` formula.
#' @return The formula with those variables replaced.
#' @keywords internal
.edt_inline_curve_vars <- function(f) {
  env <- environment(f)
  vars <- setdiff(all.vars(f), c("lroot", "root_day"))
  vals <- Filter(
    is.numeric,
    mget(vars, envir = env, inherits = TRUE, ifnotfound = list(NULL))
  )
  if (length(vals) == 0) {
    return(f)
  }
  out <- do.call(substitute, list(f, vals))
  return(stats::as.formula(out, env = env))
}

#' The default formula of the root curve
#'
#' A cubic, as a curve's window has at least four days.
#' @return The `lroot` formula.
#' @keywords internal
.edt_default_lroot <- function() {
  return(lroot ~ poly(root_day, 3))
}

#' Default priors of the root curve
#'
#' Each curve is normalised over its window, so its level has no effect and
#' its intercept is fixed at zero. Smooths get the default prior on their
#' standard deviation. `brms` rejects a prior on a class the model lacks,
#' so each is set only when the `lroot` formula has it.
#' @param formula The model formula.
#' @param sds Prior on the smooths' standard deviation.
#' @return A list of `brmsprior` objects.
#' @keywords internal
.edt_curve_priors <- function(formula, sds) {
  f <- formula$pforms$lroot
  # A prior asked for without a formula, as epidist_model_prior() allows,
  # is for the default curve.
  if (is.null(f)) {
    f <- .edt_default_lroot()
  }
  out <- list()
  if (attr(stats::terms(f), "intercept") == 1L) {
    out <- c(out, list(
      brms::prior_string("constant(0)", class = "Intercept", dpar = "lroot")
    ))
  }
  if ("sm" %in% names(.edt_formula_parts(f))) {
    out <- c(out, list(
      brms::prior_string(sds, class = "sds", dpar = "lroot")
    ))
  }
  return(out)
}

#' Priors on how fast each term of the root curve grows
#'
#' A term that follows the day gets the prior of `pgrowth` on the growth per
#' day it adds to the log curve, where that is largest over the window.
#' Without a prior the posterior is improper when every root can be on the
#' first day of the window, or on the last, as the likelihood then does not
#' fall to zero as growth gets steeper.
#'
#' The columns of a smooth, of `poly()` and of `root_day` itself have
#' different scales, so each prior reads its standard deviation from the Stan
#' data by the name of the term (see [.edt_growth_sd()]). `update()` rebuilds
#' those data, so the prior stays right when the columns change.
#'
#' A term that does not follow the day only moves the level of a curve,
#' which normalising removes. It is fixed at zero, as the intercept is, since
#' the likelihood says nothing about it.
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
  priors <- ifelse(
    attr(growth_sd, "follows"),
    paste0("normal(0, ", .edt_growth_name(names(growth_sd)), ")"),
    "constant(0)"
  )
  return(lapply(seq_along(priors), function(i) {
    return(brms::prior_string(
      priors[i],
      class = "b", coef = names(growth_sd)[i], dpar = "lroot"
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

#' Check that a prior on the root curve's smooth has a smooth to act on
#' @inheritParams .edt_stan_lq
#' @param prior The prior of the fit, or `NULL` when it is not known.
#' @return `NULL`, invisibly, or an error when the prior has `class = "sds"`
#'   for `lroot` and its formula has no smooth.
#' @keywords internal
.edt_check_smooth_prior <- function(data, formula, prior) {
  given <- prior$dpar == "lroot" & prior$class == "sds"
  if (!.edt_smooth_curve(data) || !any(given)) {
    return(invisible(NULL))
  }
  if (!"sm" %in% names(.edt_formula_parts(formula$pforms$lroot))) {
    shown <- deparse1(formula$pforms$lroot) # nolint: object_usage_linter
    cli_abort(c(
      "The prior on {.code class = \"sds\"} of {.code lroot} is for a smooth,
      but the root curve {.code {shown}} has no smooth.",
      i = "Leave the prior out, or give the curve a smooth, for example
      {.code brms::bf(mu ~ 1, lroot ~ s(root_day, k = 4))}."
    ))
  }
  return(invisible(NULL))
}

#' Standard deviation of each root curve coefficient's growth prior
#'
#' A coefficient adds itself times its column to the log curve, so its growth
#' per day is itself times the column's change in a day.
#' @inheritParams .edt_stan_lq
#' @return The standard deviation of the prior of `pgrowth` over the largest
#'   change of each column in a day, named by coefficient. It is that of
#'   `pgrowth` for a column that does not follow the day, which only needs it
#'   if it followed the day in the data of a fit being updated. The attribute
#'   `follows` says which do.
#' @keywords internal
.edt_growth_sd <- function(data, formula) {
  f <- formula$pforms$lroot
  if (is.null(f) || is.null(data[["n"]]) || !any(data$n == 0) ||
    identical(attr(f, "decomp"), "QR")) {
    return(structure(numeric(0), follows = logical(0)))
  }
  sdata <- brms::make_standata(formula, data = data)
  x <- cbind(sdata$X_lroot, sdata$Xs_lroot)
  x <- x[, colnames(x) != "Intercept", drop = FALSE]
  change <- .edt_growth_change(x, .edt_window_grid(data))
  growth <- as.numeric(gsub("[^0-9.]", "", sub(
    "normal(0,", "", .edt_priors()$pgrowth,
    fixed = TRUE
  )))
  follows <- change > 0
  return(structure(
    growth / ifelse(follows, change, 1),
    names = colnames(x), follows = follows
  ))
}

#' Largest change in a day of each column over the root window
#' @param x A matrix with a row for each row of the data.
#' @param days Output of [.edt_window_grid()].
#' @return The largest absolute change of each column between days next to
#'   each other in a curve, and zero for one that only changes by rounding.
#' @keywords internal
.edt_growth_change <- function(x, days) {
  return(vapply(seq_len(ncol(x)), function(j) {
    by_day <- matrix(x[days, j], nrow = nrow(days))
    change <- max(abs(by_day[, -1] - by_day[, -ncol(by_day)]), 0)
    return(if (change > 1e-10 * max(abs(by_day))) change else 0)
  }, numeric(1)))
}

#' Name of a growth prior's standard deviation in the Stan data
#'
#' A Stan name can only have letters, digits and `_`, so any other character
#' becomes its Unicode code point between `_u` and `_`. An underscore is kept
#' unless it could be read as part of a code or ends the name, so two terms
#' never share a name, and the name of a term depends on that term alone.
#' @param coef Names of coefficients of `lroot`.
#' @return A Stan name for each.
#' @keywords internal
.edt_growth_name <- function(coef) {
  coef <- gsub("_(?=u|$)", "_u5f_", enc2utf8(coef), perl = TRUE)
  return(vapply(coef, function(x) {
    chars <- strsplit(x, "", fixed = TRUE)[[1]]
    other <- !chars %in% c(letters, LETTERS, 0:9, "_")
    chars[other] <- sprintf("_u%x_", utf8ToInt(paste(
      chars[other],
      collapse = ""
    )))
    return(paste0("edt_growth_sd_", paste(chars, collapse = "")))
  }, character(1), USE.NAMES = FALSE))
}

#' Stop when new data give the root curve terms with no prior
#'
#' `update()` keeps the priors of the fit, so a term for a level that the
#' fit did not have would have a flat prior. A prior given to `update()` is
#' not suggested, as `brms` then drops the default priors of the fit.
#' @inheritParams .edt_stan_lq
#' @param store The store of the fit's family, with the names of its terms in
#'   `growth_terms` and whether a prior covers them all in `growth_whole`.
#' @param prior The priors given to `update()`, or `NULL` for none.
#' @return `NULL`, invisibly, or an error naming the terms.
#' @keywords internal
.edt_check_new_terms <- function(data, formula, store, prior) {
  if (is.null(store$growth_terms) || isTRUE(store$growth_whole) ||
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

#' The rows that hold the days of each root curve
#' @param data The rows of a model with [.edt_window_rows()].
#' @return A matrix of row numbers with a row for each curve and a column for
#'   each day of the window, in order.
#' @keywords internal
.edt_window_grid <- function(data) {
  # The window rows hold no individuals and belong to none.
  in_window <- data$n == 0
  if (!is.null(data[["edt_unit"]])) {
    in_window <- in_window & data[["edt_unit"]] == 0
  }
  rows <- which(in_window)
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
#' code `brms` writes for it (see [.edt_lroot_code()]), so any term `brms`
#' allows there works. Its intercept is fixed at zero, as normalising
#' removes it.
#' @param data An `epidist_tree_model` after
#'   [epidist::epidist_transform_data()].
#' @param formula The model formula.
#' @param family The model family.
#' @param prior The prior of the fit, or `NULL` when it is not known.
#' @return A `stanvars` object.
#' @keywords internal
.edt_stan_lq <- function(data, formula, family, prior = NULL) {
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
    brms::make_stancode(formula, data = data, family = family)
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
  if (is.environment(family$edt_store)) {
    family$edt_store$growth_terms <- names(growth_sd)
    family$edt_store$growth_whole <- .edt_whole_prior(prior)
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
#' process predictions they use. Each data object with a row per row of the
#' data is indexed by `edt_rows`, so the statements cost a row per day of
#' each curve rather than a row per row of the data. Any other statement
#' about the predictor stops with an error, so a form of `brms` code that
#' epidisttree does not know is never run wrongly.
#' @param code The model's Stan code, from [brms::make_stancode()] without
#'   threading.
#' @return Lines of Stan code that set `edt_lroot`, the predictor on the rows
#'   `edt_rows`, of which there are `edt_NW`.
#' @keywords internal
.edt_lroot_code <- function(code) {
  code_lines <- strsplit(code, "\n", fixed = TRUE)[[1]]
  first <- grep("^model \\{", code_lines)
  last <- c(
    grep("^generated quantities \\{", code_lines), length(code_lines) + 1L
  )
  stmts <- trimws(code_lines[seq(first, last[last > first][1] - 1L)])
  gp <- grepl("^vector\\[[^]]+\\] (rgp|gp_pred)_lroot_[0-9]+ =", stmts)
  decl <- stmts == "vector[N] lroot = rep_vector(0.0, N);"
  add <- startsWith(stmts, "lroot += ")
  by_row <- startsWith(stmts, "lroot[n] += ")
  used <- gp | decl | add | by_row
  other <- grepl("\\blroot\\b|_lroot_", stmts, perl = TRUE) & !used &
    !grepl("_lp[dm]f\\(", stmts) & !startsWith(stmts, "//")
  if (!any(decl) || any(other)) {
    .edt_lroot_abort(c(i = "Its Stan code is {.code {stmts[other][1]}}."))
  }
  # Data with a row per row of the data, as brms declares it.
  by_n <- regmatches(code_lines, regexec(
    "^\\s*(matrix\\[N,|vector\\[N\\]|array\\[N\\])[^;]*\\s(\\w+);", code_lines
  ))
  by_n <- unique(vapply(Filter(length, by_n), `[`, character(1), 3L))
  sub_rows <- function(x, pattern, replacement) {
    for (name in by_n) {
      x <- gsub(
        sprintf(pattern, name), sprintf(replacement, name), x,
        perl = TRUE
      )
    }
    return(x)
  }
  whole <- sub_rows(stmts[add], "\\b%s\\b(?!\\[)", "%s[edt_rows]")
  rowwise <- sub_rows(stmts[by_row], "\\b%s\\[n\\]", "%s[edt_rows[n]]")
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
  out <- c(
    stmts[gp], "vector[edt_NW] lroot = rep_vector(0.0, edt_NW);", whole,
    if (any(by_row)) {
      c("for (n in 1:edt_NW) {", paste0("  ", rowwise), "}")
    }
  )
  out <- gsub("\\blroot\\b", "edt_lroot", out, perl = TRUE)
  # nolint next: nonportable_path_linter.
  out <- gsub("\\b(rgp|gp_pred)_lroot_", "edt_\\1_lroot_", out, perl = TRUE)
  return(out)
}

#' The `brms` version the root curve's code is read from in the tests
#' @return A version string.
#' @keywords internal
.edt_brms_tested <- function() {
  return("2.23.0")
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

#' Variables the root curve's formula reads other than the day
#'
#' @param formula The model formula.
#' @param data The rows the variables are looked up in.
#' @return The names of the columns of `data` that the `lroot` formula
#'   reads, other than `root_day`.
#' @keywords internal
.edt_curve_vars <- function(formula, data) {
  f <- formula$pforms$lroot
  if (is.null(f)) {
    return(character(0))
  }
  vars <- setdiff(all.vars(f), c("lroot", "root_day"))
  return(intersect(vars, names(data)))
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
