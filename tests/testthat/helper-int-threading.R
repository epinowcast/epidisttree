# Helpers shared by the test-int-threading-* files.

# The log density and its gradient of the unthreaded model, and of the threaded
# one with each number of threads in `tpc`, at a few draws of the unthreaded
# one. Both come from the compiled programs. The model methods of cmdstanr are
# built without threads, where `reduce_sum` takes every row at once. The models
# run in a new R session, as compiling Stan in one that has loaded rstan, as
# any brms fit does, can fail.
density_pair <- function(code_u, code_t, sdata_u, sdata_t, tpc = 1L) {
  return(callr::r(
    function(code_u, code_t, sdata_u, sdata_t, path, tpc) {
      cmdstanr::set_cmdstan_path(path)
      compile <- function(code, threads) {
        model_dir <- tempfile("cd-model-")
        dir.create(model_dir)
        return(cmdstanr::cmdstan_model(
          cmdstanr::write_stan_file(code, dir = model_dir),
          force_recompile = TRUE, quiet = TRUE,
          cpp_options = c(
            # A log density at a few points does not need optimised code,
            # which takes a quarter longer to build.
            list(O = 0), if (threads) list(stan_threads = TRUE)
          )
        ))
      }
      mod_u <- compile(code_u, FALSE)
      fit <- suppressWarnings(mod_u$sample(
        data = sdata_u, chains = 1, iter_warmup = 20, iter_sampling = 5,
        refresh = 0, seed = 1, show_messages = FALSE,
        save_latent_dynamics = TRUE, sig_figs = 18
      ))
      # The draws on the unconstrained scale are after the columns about the
      # sampler, followed by their momenta and gradients.
      states <- utils::read.csv(
        fit$latent_dynamics_files(),
        comment.char = "#", check.names = FALSE
      )
      first <- which(names(states) == "energy__") + 1L
      n_par <- (ncol(states) - first + 1L) / 3L
      upars <- unname(as.matrix(states[seq(first, length.out = n_par)]))
      upars_file <- tempfile(fileext = ".json")
      cmdstanr::write_stan_json(list(params_r = upars), upars_file)
      # One row for each draw, with the log density first.
      density_of <- function(mod, sdata, threads = NULL) {
        sdata_file <- tempfile(fileext = ".json")
        cmdstanr::write_stan_json(sdata, sdata_file)
        out <- tempfile(fileext = ".csv")
        said <- suppressWarnings(system2(mod$exe_file(), c(
          "log_prob", paste0("unconstrained_params=", upars_file), "data",
          paste0("file=", sdata_file), "output", paste0("file=", out),
          "sig_figs=18", if (!is.null(threads)) {
            paste0("num_threads=", threads)
          }
        ), stdout = TRUE, stderr = TRUE))
        if (!is.null(attr(said, "status"))) {
          stop(paste(said, collapse = "\n"), call. = FALSE)
        }
        return(as.matrix(utils::read.csv(out, comment.char = "#")))
      }
      unthreaded <- density_of(mod_u, sdata_u)
      mod_t <- compile(code_t, TRUE)
      return(list(
        unthreaded = unthreaded,
        threaded = lapply(tpc, function(k) {
          return(density_of(mod_t, sdata_t, k))
        })
      ))
    },
    args = list(
      code_u = code_u, code_t = code_t, sdata_u = sdata_u, sdata_t = sdata_t,
      path = cmdstanr::cmdstan_path(), tpc = tpc
    )
  ))
}

# The threaded and unthreaded models agree in log density and gradient. The
# threading is static, as otherwise one thread may take every row at once.
expect_same_density <- function(data, form,
                                thr = brms::threading(
                                  2,
                                  grainsize = 3, static = TRUE
                                ),
                                tpc = 1L) {
  build <- function(fn, threads = NULL) {
    return(suppressMessages(epidist::epidist(
      data,
      formula = form, family = brms::lognormal(), fn = fn,
      threads = threads
    )))
  }
  # A small grain size gives many slices.
  out <- density_pair(
    build(brms::make_stancode), build(brms::make_stancode, thr),
    unclass(build(brms::make_standata)),
    unclass(build(brms::make_standata, thr)),
    tpc = tpc
  )
  expect_identical(dim(out$unthreaded)[1], 5L)
  expect_true(all(is.finite(out$unthreaded)))
  for (threaded in out$threaded) {
    expect_identical(dim(threaded), dim(out$unthreaded))
    gap <- abs(threaded - out$unthreaded)
    expect_lt(max(gap[, 1]), 1e-10)
    expect_lt(max(gap[, -1]), 1e-8)
  }
  return(invisible(build(brms::make_standata)))
}

# What a threaded model prints when it samples, in a new R session, for
# data that `sdata` changes.
threaded_output <- function(code_t, sdata_t) {
  out <- tempfile("cd-guard-")
  callr::r(
    function(code, sdata, path, cargs) {
      cmdstanr::set_cmdstan_path(path)
      model_dir <- tempfile("cd-model-")
      dir.create(model_dir)
      mod <- do.call(cmdstanr::cmdstan_model, c(
        list(cmdstanr::write_stan_file(code, dir = model_dir)), cargs,
        list(
          force_recompile = TRUE, quiet = TRUE,
          cpp_options = list(O = 0, stan_threads = TRUE)
        )
      ))
      try(mod$sample(
        data = sdata, chains = 1, iter_warmup = 5, iter_sampling = 5,
        refresh = 0, seed = 1, threads_per_chain = 1,
        show_messages = TRUE, show_exceptions = TRUE
      ), silent = TRUE)
      return(invisible(NULL))
    },
    args = list(
      code = code_t, sdata = sdata_t, path = cmdstanr::cmdstan_path(),
      cargs = cmdstan_compile_args(TRUE)
    ),
    stdout = out, stderr = "2>&1"
  )
  return(paste(readLines(out), collapse = "\n"))
}
