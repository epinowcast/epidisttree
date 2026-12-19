# Helpers shared by the test-int-threading-* files.

# The log density and its gradient of the unthreaded and threaded models, at
# a few draws of the unthreaded one. The model methods are loaded in a new R
# session, as loading them into one that has loaded rstan, as any brms fit
# does, segfaults on Linux.
density_pair <- function(code_u, code_t, sdata_u, sdata_t) {
  return(callr::r(
    function(code_u, code_t, sdata_u, sdata_t, path, cargs) {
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
      run <- function(mod, sdata, threads) {
        sargs <- list(
          data = sdata, chains = 1, iter_warmup = 20, iter_sampling = 5,
          refresh = 0, seed = 1, show_messages = FALSE
        )
        # One thread still splits the rows into slices of the grain size.
        if (threads) sargs$threads_per_chain <- 1
        return(suppressWarnings(do.call(mod$sample, sargs)))
      }
      fit_u <- run(compile(code_u, FALSE), sdata_u, FALSE)
      fit_t <- run(compile(code_t, TRUE), sdata_t, TRUE)
      upars <- fit_u$unconstrain_draws(format = "draws_matrix")
      out <- lapply(seq_len(nrow(upars)), function(j) {
        u <- as.numeric(upars[j, ])
        return(list(
          lp = c(fit_u$log_prob(u), fit_t$log_prob(u)),
          grad = cbind(fit_u$grad_log_prob(u), fit_t$grad_log_prob(u))
        ))
      })
      return(list(lp_t = as.numeric(fit_t$draws("lp__")), at = out))
    },
    args = list(
      code_u = code_u, code_t = code_t, sdata_u = sdata_u, sdata_t = sdata_t,
      path = cmdstanr::cmdstan_path(), cargs = cmdstan_compile_args(TRUE)
    )
  ))
}

# The threaded and unthreaded models agree in log density and gradient.
expect_same_density <- function(data, form) {
  build <- function(fn, threads = NULL) {
    return(suppressMessages(epidist::epidist(
      data,
      formula = form, family = brms::lognormal(), fn = fn,
      threads = threads
    )))
  }
  # A small grain size gives many slices.
  thr <- brms::threading(2, grainsize = 3)
  out <- density_pair(
    build(brms::make_stancode), build(brms::make_stancode, thr),
    unclass(build(brms::make_standata)),
    unclass(build(brms::make_standata, thr))
  )
  expect_true(all(is.finite(out$lp_t)))
  for (at in out$at) {
    expect_lt(abs(diff(at$lp)), 1e-10)
    expect_lt(max(abs(at$grad[, 2] - at$grad[, 1])), 1e-8)
  }
  return(invisible(build(brms::make_standata)))
}
