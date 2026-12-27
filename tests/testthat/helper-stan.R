# Helpers for tests that call the epidisttree Stan functions from R.

stan_cache <- new.env()

# The functions block of a model for `data`: the primarycensored and
# epidisttree functions, the lpmf generated for `data` and the functions that
# only the tests call. `...` goes to .edt_stan_lpmf().
edt_functions_code <- function(data, ..., extra = "") {
  return(paste(
    "functions {",
    .edt_pcd_stan_functions(),
    .edt_stan_functions(),
    .edt_stan_lpmf(data, ...),
    paste(readLines(test_path("stan", "reference.stan")), collapse = "\n"),
    extra,
    "}",
    sep = "\n"
  ))
}

# Skips a test that compiles Stan code where CmdStan is not available.
skip_if_no_cmdstan <- function() {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  skip_if(
    is.null(tryCatch(cmdstanr::cmdstan_path(), error = function(e) NULL)),
    "CmdStan not installed"
  )
  return(invisible(NULL))
}

# The R session the Stan functions run in. It never loads rstan, as on Linux
# exposed Stan code segfaults in a session that has, and any brms fit in the
# tests loads it.
stan_session <- function() {
  if (is.null(stan_cache$session) || !stan_cache$session$is_alive()) {
    stan_cache$session <- callr::r_session$new()
    stan_cache$session$run(
      function(path) cmdstanr::set_cmdstan_path(path),
      list(cmdstanr::cmdstan_path())
    )
  }
  return(stan_cache$session)
}

# The Stan functions for `data`, compiled standalone in `stan_session()`. Each
# is an R function that calls the exposed function there. Each distinct
# functions block is compiled once per session. The file name holds a hash
# of the code, so it is the cache key.
#
# A latent model has the test functions of helper-latent.R too, so that every
# test of it uses one build.
compile_edt_functions <- function(data, extra = "") {
  if (inherits(data, "epidist_tree_latent_model")) {
    extra <- paste(
      latent_integrator(data), latent_nodes_code(data), extra,
      sep = "\n"
    )
  }
  skip_if_not_installed("callr")
  path <- cmdstanr::write_stan_file(edt_functions_code(data, extra = extra))
  key <- basename(path)
  primary <- attr(data, "primary")
  if (is.null(stan_cache[[key]])) {
    fn_names <- expose_in_session(path, key)
    lpmf <- grep("_lpmf$", fn_names, value = TRUE)
    if (length(lpmf) == 0) {
      stop(
        "Compiling ", path, " exposed no _lpmf function. Exposed: ",
        if (length(fn_names) == 0) "none" else toString(fn_names), ".",
        call. = FALSE
      )
    }
    # Calls `name` once for each list of arguments in `calls`, all in one trip
    # to the session.
    run <- function(name, calls) {
      # A session that has ended is started again, and the functions exposed in
      # it again from the compiled file.
      session <- stan_session()
      if (!identical(stan_cache$pid[[key]], session$get_pid())) {
        expose_in_session(path, key)
      }
      return(session$run(function(key, name, calls) {
        return(lapply(calls, function(args) {
          return(do.call(get(key, envir = globalenv())[[name]], args))
        }))
      }, list(key, name, calls)))
    }
    stan_cache[[key]] <- lapply(
      stats::setNames(fn_names, fn_names),
      function(name) {
        return(function(...) {
          # The functions are compiled for one root prior, and data built for
          # another leave a different room for the messages of a row.
          args_primary <- stan_cache$args_primary
          stan_cache$args_primary <- NULL
          if (endsWith(name, "_lpmf") && !is.null(args_primary) &&
            !identical(args_primary, primary)) {
            stop(
              "The functions were compiled for primary = \"", primary,
              "\" and the data were built with primary = \"", args_primary,
              "\".",
              call. = FALSE
            )
          }
          return(run(name, list(list(...)))[[1]])
        })
      }
    )
    stan_cache[[key]]$call_each <- run
  }
  return(stan_cache[[key]])
}

# Stops if exposing Stan functions would rebuild CmdStan. On Linux cmdstanr
# adds a flag to CmdStan's make/local and rebuilds it if the flag is not there,
# without asking. Other jobs may be using the same CmdStan, and fail while it
# is rebuilt.
stop_if_cmdstan_rebuilds <- function(
  make_local = cmdstanr::cmdstan_make_local(),
  linux = Sys.info()[["sysname"]] == "Linux"
) {
  if (linux && !any(grepl("-fPIC", make_local, fixed = TRUE))) {
    stop(
      "The CmdStan in ", cmdstanr::cmdstan_path(), " is not built with -fPIC, ",
      "so cmdstanr would rebuild it to expose Stan functions. Use a CmdStan ",
      "that nothing else is using, run `cmdstanr::cmdstan_make_local(",
      "cpp_options = list(\"CPPFLAGS_SUNDIALS += -fPIC\"))` and then ",
      "`cmdstanr::rebuild_cmdstan()`.",
      call. = FALSE
    )
  }
  return(invisible(NULL))
}

# Expose the functions of the Stan file `path` in `stan_session()` under
# `key`, unless they already are. Returns their names.
expose_in_session <- function(path, key) {
  stop_if_cmdstan_rebuilds()
  session <- stan_session()
  if (is.null(stan_cache$pid)) stan_cache$pid <- list()
  stan_cache$pid[[key]] <- session$get_pid()
  cargs <- cmdstan_compile_args(standalone = TRUE)
  return(session$run(function(path, key, cargs) {
    if (!exists(key, envir = globalenv())) {
      # The functions are called a handful of times, so they are built
      # without optimisation, which takes less than half the time. The flags
      # are in a Makevars file that only this build reads.
      makevars <- tempfile("Makevars")
      # The flags are appended, as the last `-O` wins, so the others a site
      # sets are kept.
      writeLines(c(
        "CXXFLAGS += -O0 -g0", "CXX17FLAGS += -O0 -g0",
        "CXX14FLAGS += -O0 -g0"
      ), makevars)
      user <- Sys.getenv("R_MAKEVARS_USER", unset = NA)
      Sys.setenv(R_MAKEVARS_USER = makevars)
      on.exit(
        if (is.na(user)) {
          Sys.unsetenv("R_MAKEVARS_USER")
        } else {
          Sys.setenv(R_MAKEVARS_USER = user)
        },
        add = TRUE
      )
      mod <- do.call(cmdstanr::cmdstan_model, c(
        list(path),
        # cmdstanr exposes the functions only as it compiles them, which a
        # session started again after one has ended needs.
        list(force_recompile = TRUE), cargs
      ))
      if (!("compile_standalone" %in% names(cargs))) {
        mod$expose_functions(quiet = TRUE)
      }
      assign(key, mod$functions, envir = globalenv())
      # Each build leaves tens of megabytes of objects and a library the
      # session has already loaded. Over a few dozen models they fill the
      # temporary directory, and then the next build fails with "Error 1
      # occurred building shared library". An unlinked library stays
      # loaded.
      unlink(
        list.files(tempdir(), "^sourceCpp-", full.names = TRUE),
        recursive = TRUE
      )
    }
    fns <- as.list(get(key, envir = globalenv()))
    return(names(Filter(is.function, fns)))
  }, list(path, key, cargs)))
}

# Rows of a matrix as a list, as Stan takes a two-dimensional array.
rows <- function(m) {
  return(lapply(seq_len(nrow(m)), function(i) {
    return(m[i, ])
  }))
}

# A three-dimensional array as nested lists, as Stan data.
slabs <- function(a) {
  return(lapply(seq_len(dim(a)[1]), function(i) {
    return(rows(matrix(a[i, , ], dim(a)[2])))
  }))
}

# Number of pathway and recorded-pattern keys of rows whose events have all
# occurred.
nf <- function(st) {
  return(as.integer(nrow(st$active) * 2^ncol(st$active)))
}

# Output of .edt_data_index() as the lpmf's named arguments.
stan_index <- function(ix, g = 0L) {
  return(list(
    cfcol = rows(ix$cfcol), root = rows(ix$root),
    basis = slabs(ix$basis), term_offset = slabs(ix$offset),
    crow = rows(cbind(
      rep_len(g, length(ix$all_occurred_key)), 1L,
      seq_along(ix$all_occurred_key), ix$all_occurred_key, ix$all_wrong_key,
      seq_along(ix$all_occurred_key),
      rep_len(ix$within_day, length(ix$all_occurred_key))
    )),
    mpat = rows(ix$mpat), kmsg = rows(ix$kmsg)
  ))
}

# Output of .edt_root_children() as the lpmf's named arguments.
stan_root_children <- function(st) {
  below_root <- .edt_root_children(st)
  kb <- .edt_pack_root_children(below_root)
  return(list(kb = lapply(seq_len(dim(kb)[1]), function(g) {
    return(list(kb[g, 1, ], kb[g, 2, ]))
  })))
}

# The row and pathway indices of a prepared data set, as the lpmf's named
# arguments. With `pending_only`, every row takes the full path, as if pending
# at its observation time, and sums every root itself.
data_idx_args <- function(data, pending_only = FALSE) {
  st <- attr(data, "structure")
  comp <- .edt_components(data)
  cdata <- comp$data
  ix <- .edt_data_index(cdata)
  if (pending_only) {
    ix <- row_index(
      data_dates(cdata), cdata$edt_pathway, cdata$edt_tobs, st,
      attr(data, "max_delay"), nrow(attr(data, "delays")),
      all_occurred_key = ifelse(
        .edt_is_inf(cdata$edt_tobs), ix$all_occurred_key, 0L
      ),
      split = FALSE
    )
  }
  out <- c(stan_index(ix, cdata$edt_pathway), stan_root_children(st))
  out$crow <- rows(cbind(comp$crow, .edt_scatter(
    cbind(ix$all_occurred_key, ix$all_wrong_key), comp$crow[, 3]
  ), comp$unit, .edt_scatter(cbind(ix$within_day), comp$crow[, 3])))
  out$cmp <- rows(comp$cmp)
  return(out)
}

# Each stratum's rows, pathways and delay pmfs, as the lpmf's named
# arguments. Data that has not been through
# epidist_transform_data_model() is one stratum.
data_strata_args <- function(data) {
  if (is.null(attr(data, "edt_srow"))) {
    attr(data, "edt_srow") <- 1L
    attr(data, "edt_spmf") <- matrix(1L, 1, nrow(attr(data, "delays")))
  }
  s <- .edt_strata(data)
  return(list(
    strata = rows(cbind(s$range, s$paths, s$pmf))
  ))
}

# The recorded dates of a prepared data set, one column per event.
data_dates <- function(data) {
  return(.edt_model_dates(data))
}

# Named arguments of tree_lpmf() for the rows of `data`.
# `dpars` is a named list of parameters, each a value shared by every row or
# a vector over rows. Parameters the model fixes (see .edt_fixed()) take
# their fixed value unless given. `dates` is a row by event matrix of
# recorded dates.
# `uppers` are the last days of the recorded dates, as `dates`. They are the
# data's when `dates` is, and `dates` otherwise.
# `strata` and `index` are as from data_strata_args() and data_idx_args().
# Arguments in `...` replace those of the same name, so a test gives only
# what differs from `data`.
edt_lpmf_args <- function(data, dpars, dates = data_dates(data),
                          uppers = NULL,
                          strata = data_strata_args(data),
                          index = data_idx_args(data), ...) {
  # Checked when the compiled functions are called.
  stan_cache$args_primary <- attr(data, "primary")
  st <- attr(data, "structure")
  pp <- .edt_pairs(st)
  tabs <- .edt_tables(st, nrow(attr(data, "delays")), TRUE, pp)
  if (is.null(uppers)) {
    uppers <- if (missing(dates)) .edt_model_dates(data, "edt_u") else dates
  }
  d <- lapply(seq_len(ncol(dates)), function(e) {
    return(as.integer(dates[, e]))
  })
  names(d) <- paste0("d", seq_len(ncol(dates)))
  out <- c(
    list(
      y = data$y, g = data$edt_pathway, tobs = data$edt_tobs,
      tcens = data$edt_tcens, tref = data$edt_tref, win = data$edt_win,
      ewin = data$edt_ewin
    ),
    d,
    list(
      stratum = data$edt_stratum, w = data$n,
      uppers = rows(`storage.mode<-`(as.matrix(uppers), "integer")),
      active = rows(st$active), parent = rows(st$parent),
      pdelay = rows(st$pdelay), order = rows(st$order), depth = st$depth,
      reach = .edt_reach(st, attr(data, "max_delay"))
    ),
    strata,
    list(
      D = max(attr(data, "max_delay")),
      Dk = as.array(unname(attr(data, "max_delay"))), NF = nf(st),
      entry_reach = c(
        .edt_entry_index(attr(data, "entry"), st), .edt_error_reach_of(data),
        .edt_block_size(data)
      ),
      pairs = rows(pp$pairs), pair = rows(pp$index), closed = pp$closed,
      lags = rows(tabs$lags), tails = rows(tabs$tails),
      lagid = rows(tabs$lagid), tailid = rows(tabs$tailid)
    ),
    index,
    list(start = 1L, primary_params = numeric(0))
  )
  over <- list(...)
  out[names(over)] <- over
  # The entry event goes in with the kernel's reach, as the Stan data hold
  # them.
  # `[[` rather than `$`, which would match `entry_reach` when no `entry`
  # is given.
  if (!is.null(out[["entry"]])) {
    out$entry_reach[1] <- out[["entry"]]
    out[["entry"]] <- NULL
  }
  # Without components each row with individuals is one, under its own
  # pathway.
  if (is.null(out$cmp)) {
    n <- length(out$g)
    has <- as.integer(out$w > 0)
    out$cmp <- rows(cbind(seq_len(n), has, seq_len(n), has))
    out$crow <- lapply(seq_len(n), function(i) {
      x <- out$crow[[i]]
      x[1] <- out$g[i]
      x[6] <- i
      return(x)
    })
  }
  # The lpmf takes the per-component indices packed, as the Stan data hold
  # them.
  if (!is.null(out$term_offset)) {
    out$basis <- Map(c, out$basis, out$term_offset)
    out$term_offset <- NULL
  }
  if (!is.null(out$active)) {
    out$tree <- Map(list, out$active, out$parent, out$pdelay, out$order)
    out[c("active", "parent", "pdelay", "order")] <- NULL
  }
  if (!is.null(out$cfcol)) {
    out$cix <- Map(c, out$mpat, out$kmsg, out$root, out$cfcol)
    out[c("mpat", "kmsg", "root", "cfcol")] <- NULL
  }
  out <- c(out, lapply(dpars, rep_len, length.out = nrow(dates)))
  # Parameters the model fixes, such as offsets no formula names, are one
  # value each.
  fixed <- .edt_fixed(data)
  fixed <- fixed[setdiff(names(fixed), names(dpars))]
  out[names(fixed)] <- fixed
  return(out)
}

# Compile Stan code with cmdstanr, with the model methods only if
# `methods = TRUE`. On Linux, loading them into a session that has loaded
# rstan segfaults, so a test that needs them loads them with callr. Each
# build gets its own directory, so builds of the same code that differ in
# `...`, which goes to cmdstan_model(), keep separate executables.
compile_cmdstan_model <- function(code, methods = FALSE, ...) {
  model_dir <- tempfile("cd-model-")
  dir.create(model_dir)
  return(do.call(cmdstanr::cmdstan_model, c(
    list(cmdstanr::write_stan_file(code, dir = model_dir)),
    cmdstan_compile_args(methods),
    list(force_recompile = TRUE, quiet = TRUE, ...)
  )))
}

# Whether the Stan file `path` passes the syntax check, without building it.
# cmdstanr 1.0.0 dropped `cmdstan_model(compile = FALSE)`, as it builds the
# model when it creates it, and added `check_syntax_stan_file()`.
stan_syntax_ok <- function(path) {
  if ("check_syntax_stan_file" %in% getNamespaceExports("cmdstanr")) {
    return(isTRUE(cmdstanr::check_syntax_stan_file(path, quiet = TRUE)))
  }
  mod <- cmdstanr::cmdstan_model(path, compile = FALSE)
  return(isTRUE(mod$check_syntax(quiet = TRUE)))
}

# The arguments of cmdstanr::cmdstan_model() that build the model methods
# and the standalone functions. cmdstanr 1.0.0 dropped them, as
# `fit$init_model_methods()` and `mod$expose_functions()` build them when
# called, and `cmdstan_model()` no longer takes `...`. Older versions need
# them at compile time.
cmdstan_compile_args <- function(methods = FALSE, standalone = FALSE) {
  if (!("..." %in% names(formals(cmdstanr::cmdstan_model)))) {
    return(list())
  }
  out <- list(compile_model_methods = methods)
  if (standalone) {
    out$compile_standalone <- TRUE
  }
  return(out)
}

# Draw `j` of `fit` as an init list for `mod`, for each of its parameters.
# Parameters of size zero have no draws and get an empty array.
draw_init <- function(fit, mod, j) {
  draws <- posterior::as_draws_rvars(
    posterior::subset_draws(fit$draws(), draw = j)
  )
  pars <- names(mod$variables()$parameters)
  return(lapply(stats::setNames(pars, pars), function(p) {
    # For example `primary_params`, which is `array[0] real` with a uniform
    # primary.
    if (is.null(draws[[p]])) {
      return(array(numeric(0), dim = 0))
    }
    x <- posterior::draws_of(draws[[p]])
    if (mod$variables()$parameters[[p]]$dimensions == 0) {
      return(as.numeric(x))
    }
    return(array(as.numeric(x), dim = dim(x)[-1]))
  }))
}

# A message of the argument checks of the primarycensored C++ functions. It
# is in a compiled model only if the model calls them.
pcd_cpp_marker <- "dist_id has no C++ version"

# Expect the marker to be in the primarycensored C++ header and not in its
# Stan functions, so a reworded message fails here rather than in a binary.
expect_pcd_cpp_marker <- function() {
  include <- dirname(primarycensored::pcd_stan_header())
  header <- unlist(lapply(
    list.files(include,
      pattern = "[.]hpp$", recursive = TRUE,
      full.names = TRUE
    ),
    readLines
  ))
  expect_true(any(grepl(pcd_cpp_marker, header, fixed = TRUE)))
  stan <- primarycensored::pcd_load_stan_functions(cpp = FALSE)
  expect_false(grepl(pcd_cpp_marker, stan, fixed = TRUE))
  return(invisible(TRUE))
}

# Expect the compiled model in `binary`, a raw vector, to hold the
# primarycensored C++ functions or not.
expect_pcd_cpp <- function(binary, linked = TRUE, label = "model") {
  expect_pcd_cpp_marker()
  marker <- charToRaw(pcd_cpp_marker)
  found <- length(grepRaw(marker, binary, fixed = TRUE)) > 0
  expect_identical(found, linked, label = label)
  return(invisible(binary))
}

# The bytes of a cmdstanr model's executable.
cmdstan_binary <- function(mod) {
  path <- mod$exe_file()
  return(readBin(path, "raw", file.size(path)))
}

# The bytes of the shared library of an rstan model. rstan keeps them with
# the model by default (`save_dso = TRUE`) in an internal slot, checked with
# rstan 2.32.7, so the test is skipped if the slot is empty.
rstan_binary <- function(stanmodel) {
  binary <- stanmodel@dso@.CXXDSOMISC$dso_bin
  skip_if(
    length(binary) == 0,
    "rstan did not keep the compiled model's library"
  )
  return(binary)
}

# A simulated line list of `n` cases with two delays from onset, as a
# `epidisttree` model, for tests that fit or compile a small model.
two_delay_data <- function(n = 40, seed = 1, max_delay = 15,
                           primary = "curve") {
  withr::local_seed(seed)
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  obs <- as.Date("2025-02-20")
  sim <- simulate_epidisttree(
    n, delays,
    mean = c(3, 5), sd = c(2, 3),
    start = as.Date("2025-01-01"), end = obs, obs_date = obs
  )
  return(suppressMessages(as_epidist_tree_model(
    sim$observed, delays,
    obs_date = obs, max_delay = max_delay, primary = primary
  )))
}

# The kernel of a delay from a parent at `from` in its day, or at any time in it
# if `from` is -1, as `tree_lpmf()` builds it. The child is at its nodes if `to`
# is 1, and in its day in the first column if 0.
stan_node_kernel <- function(fns, D, id, params, from, nodes, to) {
  build <- function(to) {
    return(fns$epidisttree_node_kernel(
      D, id, params, 1L, numeric(0), from, nodes$u, nodes$glw, to
    ))
  }
  if (to == 0L) {
    return(unname(build(0L)))
  }
  return(unname(fns$epidisttree_share_days(build(1L), build(0L)[, 1])))
}

# The distributional parameters as the Stan functions take them, in the
# model's order: a vector over rows each, or one value if fixed.
stan_dpars <- function(data, dpars) {
  out <- lapply(dpars, rep_len, length.out = nrow(data))
  fixed <- .edt_fixed(data)
  out[setdiff(names(fixed), names(dpars))] <- fixed[
    setdiff(names(fixed), names(dpars))
  ]
  return(out[.edt_dpar_spec(data)$dpars])
}
