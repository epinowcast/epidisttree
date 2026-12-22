#' Row log-likelihoods from the Stan likelihood
#'
#' The log-likelihood of each row of a fit, for every draw, from
#' `tree_rows()` in the Stan code the model is fitted with (see
#' [.edt_stan_lpmf()]), so `log_lik` and `loo` use the same code as the fit.
#' The Stan code is a program with a `generated quantities` block that calls
#' `tree_rows()` once for each draw. The distributional parameters of every
#' draw and row are its data, together with the data the model is fitted
#' to, so it works for any formula `brms` allows. The arrays that depend on
#' the rows are built for the rows of `prep`, so it works for new data (see
#' [.edt_prep_arrays()]).
#' The program is compiled once for each version of the Stan code and kept in
#' the user cache directory, see [tools::R_user_dir()], so it is compiled
#' again only when the code, the package version or CmdStan changes.
#' The draws are run in blocks of
#' `getOption("epidisttree.log_lik_block", 100)`.
#'
#' It needs `cmdstanr` and CmdStan. Without them, or for a model that is not
#' supported, [.edt_log_lik()] uses the R likelihood, [.edt_upward()].
#' Latent models are not supported.
#'
#' @inheritParams epidisttree-predict
#' @return A draws by rows matrix, or `NULL` if the program cannot be used.
#' @keywords internal
.edt_stan_log_lik <- function(prep) {
  if (!isTRUE(getOption("epidisttree.stan_log_lik", TRUE))) {
    return(NULL)
  }
  if (!rlang::is_installed("cmdstanr")) {
    return(NULL)
  }
  # The settings of the fit and the parameters its formula fixes give its
  # likelihood.
  lpmf <- .edt_stan_lpmf(.edt_prep_data(prep), profile = FALSE)
  prog <- .edt_log_lik_program(prep, lpmf)
  mod <- .edt_log_lik_model(prog$code)
  if (is.null(mod)) {
    return(NULL)
  }
  nd <- prep$ndraws
  block <- getOption("epidisttree.log_lik_block", 100L)
  starts <- seq(1L, nd, by = block)
  out <- matrix(NA_real_, nd, prep$nobs)
  for (s in starts) {
    ids <- s:min(s + block - 1L, nd)
    block_data <- c(prog$data, lapply(prog$draws, function(m) {
      return(if (length(dim(m)) == 3L) {
        m[ids, , , drop = FALSE]
      } else {
        m[ids, , drop = FALSE]
      })
    }))
    block_data$edt_ndraws <- length(ids)
    fit <- mod$sample(
      data = block_data, fixed_param = TRUE, chains = 1, iter_sampling = 1,
      iter_warmup = 0, refresh = 0, show_messages = FALSE,
      show_exceptions = FALSE, sig_figs = 18
    )
    ll <- as.numeric(fit$draws("edt_ll", format = "matrix"))
    out[ids, ] <- matrix(ll, length(ids), prep$nobs)
  }
  return(out)
}

#' One row of the log-likelihood from the Stan program
#'
#' The first row computes every row for every draw and keeps them in
#' `cache`, which the rows that follow read. A `prep` the program cannot
#' handle, or a failure, is remembered, so the R likelihood takes every row.
#' @inheritParams epidisttree-predict
#' @param cache An environment from [.edt_cache_of()], or `NULL`.
#' @return A vector with one value per draw, or `NULL` for the R likelihood.
#' @keywords internal
.edt_stan_row_log_lik <- function(i, prep, cache) {
  if (is.null(cache)) {
    return(NULL)
  }
  .edt_cache_sync(cache, prep)
  if (is.null(cache$stan_ll)) {
    cache$stan_ll <- tryCatch(
      .edt_stan_log_lik(prep),
      error = function(e) {
        cli::cli_warn(c(
          "The Stan log-likelihood failed, so the R one is used.",
          x = conditionMessage(e)
        ))
        return(NULL)
      }
    )
    if (is.null(cache$stan_ll)) {
      cache$stan_ll <- FALSE
    }
  }
  if (isFALSE(cache$stan_ll)) {
    return(NULL)
  }
  return(cache$stan_ll[, i])
}

#' The Stan program and data that give the row log-likelihoods
#'
#' The data block declares each variable the likelihood is called with, from
#' the family's `vars`, with its dimensions as data so the program does not
#' depend on the size of the data. A distributional parameter a formula
#' fixes is one value. The others are one row per draw.
#' @inheritParams epidisttree-predict
#' @param lpmf The Stan code of the likelihood.
#' @return A list with the Stan code `code`, the fixed data `data`, and the
#'   draws by rows matrices `draws`.
#' @keywords internal
.edt_log_lik_program <- function(prep, lpmf) {
  info <- .edt_family_info(prep)
  spec <- info$spec
  stan_rows <- utils::modifyList(prep$data, .edt_prep_arrays(prep))
  vars <- sub("\\[start:end\\]$", "", prep$family$vars)
  vars <- setdiff(vars, "start")
  # The likelihood takes a fixed parameter as one value.
  fixed <- vapply(spec$dpars, function(dp) {
    return(.edt_fixed_dpar(prep$dpars[[dp]]))
  }, logical(1))
  decl <- character(0)
  fixed_vals <- list()
  smooth_curve <- is.null(prep$data$edt_lq)
  for (nm in setdiff(vars, if (smooth_curve) "edt_lq")) {
    x <- stan_rows[[nm]]
    # The parameters of the primary distribution are a parameter of the
    # model with no elements.
    if (is.null(x) && nm == "primary_params") {
      x <- numeric(0)
    }
    d <- .edt_stan_decl(nm, x)
    decl <- c(decl, d$decl)
    fixed_vals[names(d$data)] <- d$data
  }
  y <- as.integer(prep$data$Y)
  # A root curve with a formula is a draw by day by curve array, the
  # predictor on the rows of each curve's days normalised over the window,
  # as the Stan code of the fit computes it. A fixed curve is data.
  smooth_root <- "edt_lq" %in% vars && is.null(prep$data$edt_lq)
  curve_decl <- character(0)
  curve_setup <- character(0)
  if (smooth_root) {
    curve_decl <- c(
      "int edt_W;", "int edt_C;",
      "array[edt_ndraws] matrix[edt_W, edt_C] edt_lq_draws;"
    )
    curve_setup <- "matrix[edt_W, edt_C] edt_lq = edt_lq_draws[d];"
    fixed_vals$edt_W <- prep$data$edt_W
    fixed_vals$edt_C <- length(.edt_prep_curves(prep))
  }
  decl <- c(
    "int N;", "array[N] int Y;", "int edt_ndraws;", curve_decl,
    paste0(
      ifelse(fixed, "real ", "matrix[edt_ndraws, N] "), spec$dpars,
      ifelse(fixed, "", "_draws"), ";"
    ),
    decl
  )
  draws <- list()
  for (dp in spec$dpars[!fixed]) {
    draws[[paste0(dp, "_draws")]] <- .edt_dpar_rows(prep, dp)
  }
  if (smooth_root) {
    draws$edt_lq_draws <- .edt_curve_draws(prep)
  }
  fixed_data <- lapply(spec$dpars[fixed], function(dp) {
    return(as.numeric(prep$dpars[[dp]][1]))
  })
  names(fixed_data) <- spec$dpars[fixed]
  stan_data <- c(list(N = prep$nobs, Y = y), fixed_data, fixed_vals)
  setup <- ifelse(
    fixed, "",
    paste0(
      "vector[N] ", spec$dpars, " = to_vector(", spec$dpars,
      "_draws[d]);"
    )
  )
  call_text <- paste0(
    "tree_rows(Y, ", toString(spec$dpars), ", ", toString(vars), ")"
  )
  # The likelihood of every row starts at the first, `start`, which `brms`
  # passes before `primary_params`.
  at <- "edt_uppers, primary_params"
  n_at <- lengths(regmatches(call_text, gregexpr(at, call_text, fixed = TRUE)))
  if (n_at != 1L) {
    cli_abort(
      "The arguments of the likelihood have changed, so {.code start} does not
      follow {.code {at}}."
    )
  }
  call_text <- sub(at, "edt_uppers, 1, primary_params", call_text, fixed = TRUE)
  code <- paste(
    "functions {",
    .edt_pcd_stan_functions(),
    .edt_stan_functions(),
    lpmf,
    "}",
    "data {", paste0("  ", decl, collapse = "\n"), "}",
    "generated quantities {",
    "  matrix[edt_ndraws, N] edt_ll;",
    "  for (d in 1:edt_ndraws) {",
    paste0("    ", c(setup[nzchar(setup)], curve_setup), collapse = "\n"),
    paste0("    edt_ll[d] = to_row_vector(", call_text, ");"),
    "  }",
    "}",
    sep = "\n"
  )
  return(list(code = code, data = stan_data, draws = draws))
}

#' The Stan declaration and data of one variable
#'
#' Integers are `int`, arrays of integers and numbers have their dimensions
#' as data named `<name>_d1`, and a number matrix is a `matrix`.
#' @param name The Stan name.
#' @param x The value, as in the data `brms` gives the likelihood.
#' @return A list with `decl`, the declarations, and `data`.
#' @keywords internal
.edt_stan_decl <- function(name, x) {
  dims <- dim(x)
  if (is.null(dims)) {
    if (length(x) == 1L && name != "vreal1") {
      type <- if (is.integer(x) || x == round(x)) "int" else "real"
      return(list(
        decl = sprintf("%s %s;", type, name),
        data = stats::setNames(
          list(if (type == "int") as.integer(x) else x), name
        )
      ))
    }
    dims <- length(x)
  }
  dim_names <- paste0(name, "_d", seq_along(dims))
  dim_data <- stats::setNames(as.list(as.integer(dims)), dim_names)
  size <- toString(dim_names)
  decl <- paste0("int ", dim_names, ";", collapse = " ")
  if (is.double(x) && length(dims) == 2L && name == "edt_lq") {
    decl_body <- sprintf("matrix[%s] %s;", size, name)
    val <- x
  } else if (is.double(x)) {
    decl_body <- sprintf("array[%s] real %s;", size, name)
    val <- x
  } else {
    decl_body <- sprintf("array[%s] int %s;", size, name)
    val <- x
    storage.mode(val) <- "integer"
  }
  if (length(dims) == 1L) {
    val <- as.vector(val)
  }
  return(list(
    decl = c(decl, decl_body),
    data = c(dim_data, stats::setNames(list(val), name))
  ))
}

#' The compiled program of the row log-likelihoods
#'
#' Compiled once for each version of the code, in the user cache directory,
#' and in a new R session found there again.
#' @param code Stan code from [.edt_log_lik_program()].
#' @return A `cmdstanr` model, or `NULL` if CmdStan is not available or the
#'   code does not compile.
#' @keywords internal
.edt_log_lik_model <- function(code) {
  # The program is rebuilt for a new version of the package or of CmdStan.
  key <- rlang::hash(list(
    code, as.character(utils::packageVersion("epidisttree")),
    cmdstanr::cmdstan_version()
  ))
  held <- .edt_models[[key]]
  if (!is.null(held)) {
    return(if (isFALSE(held)) NULL else held)
  }
  cache_dir <- tools::R_user_dir("epidisttree", "cache")
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(cache_dir, paste0("log_lik_", key, ".stan"))
  if (!file.exists(path)) {
    writeLines(code, path)
  }
  if (!file.exists(sub("\\.stan$", "", path))) {
    cli::cli_inform(
      "Compiling the Stan program for the log-likelihood, once for each
      version of the code."
    )
  }
  mod <- tryCatch(
    suppressMessages(cmdstanr::cmdstan_model(path, quiet = TRUE)),
    error = function(e) {
      cli::cli_warn(c(
        "The Stan program for the log-likelihood did not compile, so the R
        likelihood is used.",
        x = conditionMessage(e)
      ))
      return(NULL)
    }
  )
  # A failure is kept too, so the code is not compiled again.
  assign(key, mod %||% FALSE, envir = .edt_models)
  return(mod)
}

.edt_models <- new.env(parent = emptyenv())

#' The log root curves of every draw
#'
#' Each curve is the `lroot` predictor on the rows that hold its days (see
#' [.edt_window_days()]), normalised over the window by draw, as
#' [.edt_root_curve()]
#' does for the R likelihood.
#' @inheritParams epidisttree-predict
#' @return A draw by day by curve array.
#' @keywords internal
.edt_curve_draws <- function(prep) {
  curve_rows <- do.call(
    rbind, lapply(.edt_prep_curves(prep), .edt_window_days, prep = prep)
  )
  lroot <- matrix(brms::get_dpar(prep, "lroot"), nrow = prep$ndraws)
  out <- array(0, c(prep$ndraws, ncol(curve_rows), nrow(curve_rows)))
  for (k in seq_len(nrow(curve_rows))) {
    lr <- lroot[, curve_rows[k, ], drop = FALSE]
    mx <- apply(lr, 1, max)
    out[, , k] <- lr - (mx + log(rowSums(exp(lr - mx))))
  }
  return(out)
}
