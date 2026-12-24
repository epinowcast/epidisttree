# Helpers shared by the test-int-threading-* files.

# The log density and its gradient of the unthreaded and threaded models, at
# a few draws of the unthreaded one. The model methods are loaded in a new R
# session, as loading them into one that has loaded rstan, as any brms fit
# does, segfaults on Linux.
density_pair <- function(code_u, code_t, sdata_u, sdata_t, tpc = 1L) {
  return(callr::r(
    function(code_u, code_t, sdata_u, sdata_t, path, cargs, tpc) {
      cmdstanr::set_cmdstan_path(path)
      compile <- function(code, threads) {
        model_dir <- tempfile("cd-model-")
        dir.create(model_dir)
        return(do.call(cmdstanr::cmdstan_model, c(
          list(cmdstanr::write_stan_file(code, dir = model_dir)), cargs,
          list(
            force_recompile = TRUE, quiet = TRUE,
            cpp_options = c(
              # A log density at a few points does not need optimised code,
              # which takes a quarter longer to build.
              list(O = 0), if (threads) list(stan_threads = TRUE)
            )
          )
        )))
      }
      run <- function(mod, sdata, threads, per_chain = 1) {
        sargs <- list(
          data = sdata, chains = 1, iter_warmup = 20, iter_sampling = 5,
          refresh = 0, seed = 1, show_messages = FALSE
        )
        # One thread still splits the rows when the threading is static.
        if (threads) sargs$threads_per_chain <- per_chain
        return(suppressWarnings(do.call(mod$sample, sargs)))
      }
      fit_u <- run(compile(code_u, FALSE), sdata_u, FALSE)
      mod_t <- compile(code_t, TRUE)
      fit_t <- run(mod_t, sdata_t, TRUE, tpc[1])
      # The same draws whatever the number of threads.
      lp_by <- lapply(tpc, function(k) {
        return(as.numeric(run(mod_t, sdata_t, TRUE, k)$draws("lp__")))
      })
      upars <- fit_u$unconstrain_draws(format = "draws_matrix")
      out <- lapply(seq_len(nrow(upars)), function(j) {
        u <- as.numeric(upars[j, ])
        return(list(
          lp = c(fit_u$log_prob(u), fit_t$log_prob(u)),
          grad = cbind(fit_u$grad_log_prob(u), fit_t$grad_log_prob(u))
        ))
      })
      return(list(
        lp_t = as.numeric(fit_t$draws("lp__")), lp_by = lp_by, at = out
      ))
    },
    args = list(
      code_u = code_u, code_t = code_t, sdata_u = sdata_u, sdata_t = sdata_t,
      path = cmdstanr::cmdstan_path(), cargs = cmdstan_compile_args(TRUE),
      tpc = tpc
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
  for (lp in out$lp_by) {
    expect_identical(lp, out$lp_by[[1]])
  }
  expect_true(all(is.finite(out$lp_t)))
  for (at in out$at) {
    expect_lt(abs(diff(at$lp)), 1e-10)
    expect_lt(max(abs(at$grad[, 2] - at$grad[, 1])), 1e-8)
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
