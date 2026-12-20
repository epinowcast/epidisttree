skip_on_cran()

# What `epidist()` passes to `brms::brm()` for a `backend`, with the
# environment variables set while it runs. Nothing is compiled.
fit_args <- function(data, backend, vars) {
  capture <- function(...) {
    env <- Sys.getenv(vars, unset = NA, names = TRUE)
    return(list(args = list(...), env = env))
  }
  return(suppressMessages(epidist::epidist(
    data,
    family = brms::lognormal(), backend = backend, fn = capture
  )))
}

test_that("epidist() compiles epidisttree with the primarycensored header", {
  data <- two_delay_data()
  header <- primarycensored::pcd_stan_header()
  code <- suppressMessages(epidist::epidist(
    data,
    family = brms::lognormal(), fn = brms::make_stancode
  ))
  for (backend in c("cmdstanr", "rstan")) {
    want <- primarycensored::pcd_stan_compile_args(code, backend)
    # epidisttree's Stan code uses functions the header provides, so each
    # backend has something to pass, and rstan passes it in the environment.
    expect_gt(length(want$stan_model_args), 0)
    if (backend == "rstan") {
      expect_gt(length(want$env), 0)
    }
    out <- fit_args(data, backend, c("PKG_CXXFLAGS", names(want$env)))
    # Each backend gets the header itself: cmdstanr as its user header and
    # rstan through the compiler flags.
    if (backend == "cmdstanr") {
      expect_identical(out$args$stan_model_args$user_header, header)
    } else {
      expect_true(grepl(header, out$env[["PKG_CXXFLAGS"]], fixed = TRUE))
    }
    # And everything else primarycensored asks for epidisttree's code.
    for (arg in names(want$stan_model_args)) {
      expect_identical(
        out$args$stan_model_args[[arg]], want$stan_model_args[[arg]],
        label = paste(backend, arg)
      )
    }
    for (var in names(want$env)) {
      expect_true(
        grepl(want$env[[var]], out$env[[var]], fixed = TRUE),
        label = paste(backend, var)
      )
    }
  }
})

skip_if_no_cmdstan()

test_that("the header is linked and leaves the cmdstanr density unchanged", {
  data <- two_delay_data()
  build <- function(fn) {
    return(suppressMessages(epidist::epidist(
      data,
      family = brms::lognormal(), fn = fn
    )))
  }
  code <- build(brms::make_stancode)
  sdata <- unclass(build(brms::make_standata))
  # The executables, not the model methods, as cmdstanr compiles the methods
  # without the user header. `diagnose()` runs an executable at an init and
  # gives its log density and its autodiff gradient (`model`), which do not
  # depend on the finite differences it also reports. It exits with an
  # error when those differ from the gradient by more than `error`, which is
  # raised from 1e-6 as the differences carry rounding of about 3e-6.
  mods <- list(
    plain = compile_cmdstan_model(code, methods = FALSE),
    header = compile_cmdstan_model(
      code,
      methods = FALSE, user_header = primarycensored::pcd_stan_header()
    )
  )
  expect_pcd_cpp(cmdstan_binary(mods$plain), linked = FALSE, label = "plain")
  expect_pcd_cpp(cmdstan_binary(mods$header), label = "with header")
  fit <- suppressWarnings(mods$plain$sample(
    data = sdata, chains = 1, iter_warmup = 20, iter_sampling = 5,
    refresh = 0, seed = 1, show_messages = FALSE
  ))
  for (j in seq_len(5)) {
    init <- list(draw_init(fit, mods$plain, j))
    out <- lapply(mods, function(mod) {
      return(suppressMessages(mod$diagnose(
        data = sdata, init = init, seed = 1, error = 1e-4
      )))
    })
    expect_lt(abs(out$header$lp() - out$plain$lp()), 1e-8)
    # The header's gradients are analytical, so they differ by rounding.
    grads <- lapply(out, function(d) d$gradients()$model)
    expect_lt(max(abs(grads$header - grads$plain)), 1e-6)
  }
})

test_that("the primarycensored code defines every function it calls", {
  # Names of the functions a block of Stan code defines.
  defined <- function(code) {
    src <- strsplit(code, "\n", fixed = TRUE)[[1]]
    pattern <- paste0(
      "^\\s*(real|int|vector|matrix|void|array\\[[^]]*\\]\\s*\\w+)",
      "\\s+(\\w+)\\s*\\("
    )
    hits <- regmatches(src, regexec(pattern, src))
    return(unique(vapply(Filter(length, hits), `[`, character(1), 3)))
  }
  full <- primarycensored::pcd_load_stan_functions(cpp = FALSE)
  code <- .edt_pcd_stan_functions()
  called <- unique(unlist(regmatches(
    code, gregexpr("\\b\\w+(?=\\()", code, perl = TRUE)
  )))
  needed <- intersect(
    c("primarycensored_sone_pmf_vectorized", called), defined(full)
  )
  expect_true("primarycensored_sone_pmf_vectorized" %in% needed)
  expect_setequal(intersect(needed, defined(code)), needed)
})

test_that("the primarycensored functions are read once", {
  first <- .edt_pcd_stan_functions()
  elapsed <- system.time({
    second <- .edt_pcd_stan_functions()
  })[["elapsed"]]
  expect_identical(second, first)
  expect_lt(elapsed, 0.5)
})
