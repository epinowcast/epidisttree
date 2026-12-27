test_that("the R likelihood with a root curve matches brute force", {
  toy <- toy_structure()
  D <- 5L
  withr::local_seed(34)
  # The window starts 6 days before the anchor, so the grid runs past its
  # start and the root gets no mass there.
  tref <- -6L
  W <- 25L
  for (rt in c(TRUE, FALSE)) {
    pars <- toy_pars(D)
    pars$lroot <- toy_lroot(W)
    for (entry in c(0L, 3L)) {
      if (!rt && entry > 0L) next
      for (case in names(toy_cases())) {
        x <- toy_cases()[[case]]
        dates <- x$dates[
          match(toy$st$events, c("onset", "report", "hosp", "death"))
        ]
        win <- x$tobs - tref + 1L
        tobs <- if (rt) x$tobs else Inf
        up <- upward_of(
          dates, 1L, tobs, tref, win, pars, toy$st, D,
          entry = entry
        )
        for (s in 1:2) {
          bf <- brute_loglik(
            dates, 1L, tobs, tref, win, pars, toy$st, D,
            s = s, entry = entry
          )
          expect_equal(up$loglik[s], bf,
            tolerance = 1e-10,
            label = paste(case, rt, entry, s)
          )
        }
      }
    }
  }
})

test_that("a flat root curve gives the flat prior", {
  toy <- toy_structure()
  D <- 5L
  pars <- toy_pars(D)
  x <- toy_cases()$onset_missing
  dates <- x$dates[match(toy$st$events, c("onset", "report", "hosp", "death"))]
  tref <- -40L
  win <- x$tobs - tref + 1L
  flat <- upward_of(dates, 1L, x$tobs, tref, win, pars, toy$st, D)
  pars$lroot <- matrix(-log(win), 2, win)
  curve <- upward_of(dates, 1L, x$tobs, tref, win, pars, toy$st, D)
  expect_equal(curve$loglik, flat$loglik, tolerance = 1e-12)
})

test_that("the root curve gives no mass before its window", {
  withr::local_seed(1)
  toy <- toy_structure()
  D <- 5L
  pars <- toy_pars(D)
  pars$lroot <- toy_lroot(8L)
  x <- toy_cases()$only_report
  dates <- x$dates[match(toy$st$events, c("onset", "report", "hosp", "death"))]
  up <- upward_of(dates, 1L, x$tobs, -2L, x$tobs + 3L, pars, toy$st, D)
  root <- up$bel[[up$order[1]]]
  expect_true(all(root[, up$grid < -2L] == 0))
  expect_true(all(root[, up$grid >= -2L & up$grid <= 0L] > 0))
})

curve_data <- function(...) {
  toy <- toy_structure()
  return(suppressMessages(as_epidist_tree_model(
    toy_linelist(), toy$delays,
    obs_date = as.Date("2025-01-10"), max_delay = 5,
    ...
  )))
}

# The prior covariance of the root curve's coefficients that follow the day,
# from the means and standard deviations in the Stan data.
growth_coef_cov <- function(s) {
  coefs <- c(setdiff(colnames(s$X_lroot), "Intercept"), colnames(s$Xs_lroot))
  in_smooth <- coefs %in% colnames(s$Xs_lroot)
  sds <- unlist(s[.edt_growth_name(coefs)])
  # Each coefficient less its mean given those before it is independent.
  less <- diag(length(coefs))
  for (j in seq_along(coefs)) {
    on <- s[[.edt_growth_name(coefs[j], "on")]]
    same <- in_smooth == in_smooth[j]
    if (!is.null(on)) less[j, same] <- less[j, same] - on
  }
  root <- solve(less, diag(sds, length(sds)))
  return(tcrossprod(root))
}

# The prior covariance of growth on each day of the one root curve.
growth_prior_cov <- function(s, rows = as.integer(s$edt_grid)) {
  x <- cbind(s$X_lroot, s$Xs_lroot)
  x <- x[rows, colnames(x) != "Intercept", drop = FALSE]
  return(diff(x) %*% growth_coef_cov(s) %*% t(diff(x)))
}

test_that("a root curve spans date_min to obs_date", {
  data <- curve_data(primary = "curve")
  # The window starts on date_min, by default the earliest day a root can
  # fall on. The second row has no onset, so its root is on or after its
  # report on 4 January less 5 days.
  start <- as.Date("2024-12-30")
  expect_identical(as.numeric(attr(data, "date_min")), as.numeric(start))
  expect_identical(attr(data, "edt_W"), 12L)
  anchor <- as.integer(data$.anchor)
  expect_identical(data$edt_tref, as.integer(start) - anchor)
  expect_identical(data$edt_win, rep(12L, 3))
  expect_identical(data$root_day, rep(0L, 3))
  given <- curve_data(primary = "curve", date_min = as.Date("2024-12-20"))
  expect_identical(attr(given, "edt_W"), 22L)
  expect_identical(given$edt_win[1], 22L)
})

test_that("a smooth root curve is computed once from the brms basis", {
  data <- curve_data(primary = "curve")
  build <- function(fn, ...) {
    return(epidist::epidist(
      data,
      formula = brms::bf(mu ~ 1), family = brms::lognormal(), fn = fn, ...
    ))
  }
  sdata <- build(brms::make_standata)
  W <- attr(data, "edt_W")
  # One row per day of the window, with no individuals, holds the basis.
  expect_identical(sdata$N, 3L + W)
  expect_identical(as.numeric(tail(sdata$vreal1, W)), rep(0, W))
  expect_identical(as.integer(sdata$edt_grid), 3L + seq_len(W))
  code <- build(brms::make_stancode)
  # brms's own predictor code, run on the window rows.
  expect_match(
    code,
    paste0(
      "edt_lroot += Intercept_lroot + Xs_lroot[edt_rows] * bs_lroot;"
    ),
    fixed = TRUE
  )
  expect_match(
    code, "edt_lroot[((c - 1) * edt_W + 1):(c * edt_W)]",
    fixed = TRUE
  )
  expect_match(code, "Intercept_lroot = 0;", fixed = TRUE)
  # With threading the curve is passed to every slice.
  threaded <- build(brms::make_stancode, threads = brms::threading(2))
  expect_match(threaded, "matrix edt_lq", fixed = TRUE)
})

test_that("the default root curve has eight basis functions", {
  data <- curve_data(primary = "curve")
  expect_gte(attr(data, "edt_W"), 8L)
  sdata <- epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    fn = brms::make_standata
  )
  # Eight basis functions, less the intercept, with no penalty.
  expect_identical(ncol(sdata$Xs_lroot), 7L)
  expect_false(any(startsWith(names(sdata), "Zs_lroot")))
})

test_that("the default root curve has a growth prior on each term and no sd", {
  data <- curve_data(primary = "curve")
  prior <- epidist::epidist_model_prior(data, NULL)
  expect_false(any(prior$class == "sds"))
  prior <- epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    fn = function(formula, data, prior, ...) prior
  )
  expect_false(any(prior$class == "sds"))
  code <- epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    fn = brms::make_stancode
  )
  means <- c("0", sprintf(
    "dot_product(edt_growth_on_sroot_day_%d, bs_lroot)", 2:7
  ))
  for (i in 1:7) {
    expect_match(code, sprintf(
      "bs_lroot[%d] | %s, edt_growth_sd_sroot_day_%d", i, means[i], i
    ), fixed = TRUE)
  }
})

test_that("people's rows are spread over the window once they are merged", {
  toy <- toy_structure()
  linelist <- toy_linelist()[rep(1:3, c(4, 1, 1)), ]
  build <- function(as_model) {
    model <- suppressMessages(as_model(
      linelist, toy$delays,
      obs_date = as.Date("2025-01-10"), max_delay = 5
    ))
    return(suppressMessages(epidist::epidist(
      model,
      formula = brms::bf(mu ~ 1), family = brms::lognormal(),
      fn = function(formula, data, ...) data
    )))
  }
  days <- function(x) x$root_day[x$n > 0]
  marginal <- build(as_epidist_tree_model)
  # The four identical people stay one row.
  expect_identical(sort(marginal$n[marginal$n > 0]), c(1, 1, 4))
  expect_identical(days(marginal), c(2L, 6L, 10L))
  latent <- build(as_epidist_tree_latent_model)
  expect_identical(days(latent), c(1L, 3L, 5L, 7L, 9L, 11L))
  # The window's own rows are as before.
  for (x in list(marginal, latent)) {
    expect_identical(x$root_day[x$n == 0], 0:11)
  }
})

test_that("the growth prior hardly depends on the number of people", {
  delays <- epidisttree_delays("onset", "report")
  start <- as.Date("2025-01-01")
  growth_of <- function(n, curve) {
    onset <- start + round(seq(0, 70, length.out = n))
    model <- suppressMessages(as_epidist_tree_model(
      data.frame(onset, report = onset + seq_len(n) %% 7), delays,
      obs_date = Inf, date_min = start, max_delay = 10
    ))
    s <- unclass(suppressMessages(epidist::epidist(
      model,
      formula = brms::bf(mu ~ 1, curve), family = brms::lognormal(),
      fn = brms::make_standata
    )))
    return(sqrt(diag(growth_prior_cov(s))))
  }
  for (curve in list(.edt_default_lroot(70), lroot ~ poly(root_day, 3))) {
    want <- growth_of(300, curve)
    for (n in c(20, 295, 303, 1000)) {
      expect_lt(max(abs(growth_of(n, curve) - want)), 0.001)
    }
  }
})

test_that("users can change the root curve's basis size and sd prior", {
  data <- curve_data(primary = "curve")
  expect_gt(attr(data, "edt_W"), 8L)
  sdata <- epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1, lroot ~ s(root_day, k = 8)),
    family = brms::lognormal(), fn = brms::make_standata
  )
  expect_identical(ncol(sdata$Zs_lroot_1_1), 6L)
  code <- epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1, lroot ~ s(root_day, k = 8)),
    family = brms::lognormal(),
    prior = brms::prior(normal(0, 2), class = "sds", dpar = "lroot"),
    fn = brms::make_stancode
  )
  expect_match(code, "normal_lpdf(sds_lroot_1 | 0, 2)", fixed = TRUE)
})

test_that("the root curve's basis size can be a variable", {
  data <- curve_data(primary = "curve")
  fit_k <- function(k) {
    return(epidist::epidist(
      data,
      formula = brms::bf(mu ~ 1, lroot ~ s(root_day, k = k)),
      family = brms::lognormal(), fn = brms::make_standata
    ))
  }
  sdata <- fit_k(8)
  expect_identical(ncol(sdata$Zs_lroot_1_1), 6L)
})

test_that("a piecewise constant root curve has no linear term", {
  data <- curve_data(primary = "curve")
  # Degree-zero P-splines: a level per block of days, as a random effect.
  code <- epidist::epidist(
    data,
    formula = brms::bf(
      mu ~ 1, lroot ~ s(root_day, bs = "ps", m = c(-1, 0), k = 4)
    ),
    family = brms::lognormal(), fn = brms::make_stancode
  )
  expect_match(
    code,
    "edt_lroot += Intercept_lroot + Zs_lroot_1_1[edt_rows] * s_lroot_1_1;",
    fixed = TRUE
  )
  expect_no_match(code, "Xs_lroot", fixed = TRUE)
})

test_that("the piecewise constant root curve model is valid Stan", {
  skip_if_no_cmdstan()
  data <- curve_data(primary = "curve")
  code <- epidist::epidist(
    data,
    formula = brms::bf(
      mu ~ 1, lroot ~ s(root_day, bs = "ps", m = c(-1, 0), k = 4)
    ),
    family = brms::lognormal(), fn = brms::make_stancode
  )
  path <- withr::local_tempfile(fileext = ".stan")
  writeLines(code, path)
  expect_true(stan_syntax_ok(path))
})

# Stan code and data for a root curve formula, or a list of the formulas of a
# non-linear one, with a site column.
curve_build <- function(lroot, fn = brms::make_stancode, ...) {
  sited <- curve_data(primary = "curve")
  sited$site <- c("a", "b", "a")
  return(epidist::epidist(
    sited,
    formula = brms::bf(mu ~ 1, flist = c(lroot)),
    family = brms::lognormal(), fn = fn, ...
  ))
}

test_that("a smooth with a penalty has a normal(0, 1) prior on its sd", {
  code <- curve_build(lroot ~ s(root_day, k = 4))
  expect_match(code, "normal_lpdf(sds_lroot_1 | 0, 1)", fixed = TRUE)
})

test_that("a root curve formula with no day in it is an error", {
  toy <- toy_structure()
  linelist <- toy_linelist()
  linelist$site <- c("a", "b", "a")
  models <- lapply(
    list(as_epidist_tree_model, as_epidist_tree_latent_model),
    function(as_model) {
      return(suppressMessages(as_model(
        linelist, toy$delays,
        obs_date = as.Date("2025-01-10"), max_delay = 5
      )))
    }
  )
  build <- function(data, ...) {
    return(epidist::epidist_formula_model(data, brms::bf(mu ~ 1, ...)))
  }
  for (data in models) {
    for (flat in list(lroot ~ site, lroot ~ 1, lroot ~ (1 | site))) {
      expect_error(build(data, flat), "root_day", fixed = TRUE)
      expect_error(build(data, flat), "primary = \"uniform\"", fixed = TRUE)
    }
    nl <- brms::nlf(lroot ~ a)
    expect_error(build(data, nl, a ~ site), "root_day", fixed = TRUE)
    # The day may be anywhere in the formula, or in one that it uses.
    expect_no_error(build(data, lroot ~ offset(-0.1 * root_day)))
    expect_no_error(build(data, nl, a ~ 0 + root_day))
  }
  # Without a curve to estimate there is nothing to check.
  uniform <- curve_data(primary = "uniform")
  expect_no_error(build(uniform))
})

test_that("the root curve takes brms terms beyond smooths of the day", {
  skip_if_no_cmdstan()
  terms <- list(
    lroot ~ root_day,
    lroot ~ poly(root_day, 2),
    lroot ~ t2(root_day, k = 4),
    lroot ~ gp(root_day, k = 5),
    lroot ~ s(root_day, k = 3) + site,
    lroot ~ s(root_day, by = site, k = 3),
    lroot ~ s(root_day, k = 3) + (1 | site)
  )
  for (lroot in terms) {
    code <- curve_build(lroot)
    path <- withr::local_tempfile(fileext = ".stan")
    writeLines(code, path)
    expect_true(stan_syntax_ok(path), label = deparse(lroot))
  }
})

# Formulas of a non-linear root curve and of its parameters.
nl_curves <- function() {
  return(list(
    line = list(brms::nlf(lroot ~ a * root_day), a ~ 1),
    vector = list(
      brms::nlf(lroot ~ a + day, loop = FALSE), a ~ site,
      brms::nlf(day ~ b + root_day), b ~ 1
    ),
    terms = list(
      brms::nlf(lroot ~ a + exp(b) * root_day),
      a ~ s(root_day, k = 3) + (1 | site), b ~ gp(root_day, k = 5)
    ),
    shared = list(brms::nlf(lroot ~ a * root_day), brms::nlf(pmiss ~ a), a ~ 1)
  ))
}

test_that("a non-linear root curve is valid Stan", {
  skip_if_no_cmdstan()
  curves <- nl_curves()
  for (name in names(curves)) {
    code <- suppressMessages(curve_build(curves[[name]]))
    path <- withr::local_tempfile(fileext = ".stan")
    writeLines(code, path)
    expect_true(stan_syntax_ok(path), label = name)
  }
})

test_that("a non-linear root curve is computed on the days of the window", {
  code <- suppressMessages(curve_build(nl_curves()$terms))
  has <- function(x) expect_match(code, x, fixed = TRUE)
  has("vector[edt_NW] edt_nlp_a = rep_vector(0.0, edt_NW);")
  has("Zs_a_1_1[edt_rows] * s_a_1_1;")
  has("edt_nlp_a[n] += r_1_a_1[J_1[edt_rows[n]]] * Z_1_a_1[edt_rows[n]];")
  has("edt_nlp_b += X_b[edt_rows] * b_b + edt_gp_pred_b_1[Jgp_b_1[edt_rows]];")
  has(paste(
    "edt_lroot[n] = (edt_nlp_a[n] + exp(edt_nlp_b[n]) *",
    "C_lroot_1[edt_rows[n]]);"
  ))
  code <- suppressMessages(curve_build(nl_curves()$vector))
  has("edt_lroot = (edt_nlp_a + edt_nlp_day);")
})

test_that("a covariate of a non-linear parameter gives a curve per value", {
  sdata <- suppressMessages(curve_build(
    list(brms::nlf(lroot ~ a * root_day), a ~ site),
    fn = brms::make_standata
  ))
  expect_identical(sdata$edt_C, 2L)
})

test_that("a column goes before a workspace number, but not in a setting", {
  data <- curve_data(primary = "curve")
  data$dose <- c(1, 2, 1)
  # `n` is also a column, but one the model adds.
  dose <- 3
  n <- 4
  put_in <- function(...) {
    out <- epidist::epidist_formula_model(data, brms::bf(mu ~ 1, ...))
    return(deparse1(utils::tail(out$pforms, 1)[[1]][[3]]))
  }
  same <- function(f) {
    return(expect_identical(put_in(f), deparse1(f[[3]])))
  }
  same(lroot ~ I(root_day * dose))
  same(lroot ~ dose * root_day)
  same(lroot ~ s(root_day, by = dose))
  same(lroot ~ t2(root_day, dose))
  expect_identical(
    put_in(lroot ~ s(root_day, by = dose, k = n)),
    "s(root_day, by = dose, k = 4)"
  )
  expect_identical(
    put_in(lroot ~ dose + gp(root_day, k = dose + n)),
    "dose + gp(root_day, k = 3 + 4)"
  )
  expect_identical(
    put_in(lroot ~ poly(root_day, n - 1)), "poly(root_day, 4 - 1)"
  )
  # A setting of NULL stays in its place.
  expect_identical(
    put_in(lroot ~ s(root_day, m = NULL, k = n)),
    "s(root_day, m = NULL, k = 4)"
  )
  nl <- brms::nlf(lroot ~ a * root_day)
  expect_identical(
    put_in(nl, a ~ I(root_day * dose) + s(root_day, k = dose)),
    "I(root_day * dose) + s(root_day, k = 3)"
  )
  # The curve then has one curve for each value of the column.
  forms <- list(
    list(lroot ~ I(root_day * dose)),
    list(brms::nlf(lroot ~ a * root_day * dose / n), a ~ 1)
  )
  for (form in forms) {
    sdata <- suppressMessages(epidist::epidist(
      data,
      formula = brms::bf(mu ~ 1, flist = form),
      family = brms::lognormal(), fn = brms::make_standata
    ))
    expect_identical(sdata$edt_C, 2L)
  }
  expect_length(unique(sdata$C_lroot_2), 2L)
})

test_that("numbers named in a non-linear root curve are put in", {
  build <- function() {
    # A number with the name of a parameter or a column is not used for it.
    a <- 7
    root_day <- 9
    n_knots <- 3
    shift <- 2
    forms <- brms::bf(
      mu ~ 1, brms::nlf(lroot ~ a * (root_day - shift)),
      a ~ s(root_day, k = n_knots)
    )
    return(epidist::epidist_formula_model(
      curve_data(primary = "curve"), forms
    )$pforms)
  }
  forms <- build()
  expect_identical(deparse1(forms$lroot), "lroot ~ a * (root_day - 2)")
  expect_true(attr(forms$lroot, "nl"))
  expect_identical(deparse1(forms$a), "a ~ s(root_day, k = 3)")
})

test_that("the curve's predictor code stops on statements it does not know", {
  code <- paste(
    "data {", "  int N;", "  matrix[N, 2] X_lroot;", "}", "model {",
    "    vector[N] lroot = rep_vector(0.0, N);",
    "    lroot += X_lroot * b_lroot;", "%s", "}",
    sep = "\n"
  )
  out <- .edt_lroot_code(sprintf(code, ""))
  expect_true("edt_lroot += X_lroot[edt_rows] * b_lroot;" %in% out)
  expect_error(
    .edt_lroot_code(sprintf(code, "    lroot = exp(lroot);")),
    "lroot = exp\\(lroot\\)" # nolint: nonportable_path_linter.
  )
  expect_error(
    .edt_lroot_code(sprintf(code, "    lroot += X_lroot[, 1] * b_lroot[1];")),
    "X_lroot"
  )
  expect_error(.edt_lroot_code("model {\n}"), "cannot evaluate")
})

test_that("brms writes the root curve's code in the form epidisttree reads", {
  # epidisttree reruns these statements from brms's code (see
  # .edt_lroot_code()). A brms release that writes them another way fails
  # here, so the reader is checked against it before it is used.
  code <- curve_build(
    lroot ~ s(root_day, k = 3) + gp(root_day, k = 5) + (1 | site)
  )
  stmts <- trimws(strsplit(code, "\n", fixed = TRUE)[[1]])
  model <- stmts[seq(grep("^model \\{", stmts), length(stmts))]
  expect_true(all(c(
    "vector[N] lroot = rep_vector(0.0, N);",
    paste0(
      "lroot += Intercept_lroot + Xs_lroot * bs_lroot",
      " + Zs_lroot_1_1 * s_lroot_1_1 + gp_pred_lroot_1[Jgp_lroot_1];"
    ),
    "lroot[n] += r_1_lroot_1[J_1[n]] * Z_1_lroot_1[n];",
    "vector[Nsubgp_lroot_1] gp_pred_lroot_1 = Xgp_lroot_1 * rgp_lroot_1;"
  ) %in% model), label = paste("brms", utils::packageVersion("brms")))
  expect_true(any(startsWith(
    model, "vector[NBgp_lroot_1] rgp_lroot_1 = sqrt(spd_gp_exp_quad("
  )))
})

test_that("an unknown form of the curve's code names the brms version", {
  expect_error(
    .edt_lroot_code("model {\n}"),
    as.character(utils::packageVersion("brms")),
    fixed = TRUE
  )
  expect_error(.edt_lroot_code("model {\n}"), .edt_brms_tested(), fixed = TRUE)
})

test_that("a Gaussian process per group is read on the days of the window", {
  # brms adds each group's process to that group's rows of the data, so the
  # days of the window are read from the result.
  for (curve in list(
    lroot ~ gp(root_day, by = site, k = 5), lroot ~ gp(root_day, by = site)
  )) {
    code <- curve_build(curve)
    for (part in c(
      "vector[N] edt_by_lroot = rep_vector(0.0, N);",
      paste0(
        "edt_by_lroot[Igp_lroot_1_", 1:2, "] += Cgp_lroot_1_", 1:2,
        " .* edt_gp_pred_lroot_1_", 1:2, "[Jgp_lroot_1_", 1:2, "];"
      ),
      "edt_lroot += edt_by_lroot[edt_rows];"
    )) {
      expect_match(code, part, fixed = TRUE)
    }
  }
})

test_that("a Gaussian process with a value for each row is read by day", {
  code <- curve_build(lroot ~ gp(root_day, k = 5, gr = FALSE))
  expect_match(
    code, "edt_lroot += Intercept_lroot + edt_gp_pred_lroot_1[edt_rows];",
    fixed = TRUE
  )
})

test_that("a sparse root curve is an error that says what to change", {
  expect_error(
    curve_build(brms::lf(lroot ~ root_day, sparse = TRUE)),
    "sparse = TRUE",
    fixed = TRUE
  )
})

test_that("the root curve's default priors follow its terms", {
  priors <- function(lroot) {
    p <- .edt_curve_priors(brms::bf(mu ~ 1, lroot), "normal(0, 1)")
    return(vapply(p, function(x) x$class, character(1)))
  }
  # Those of a non-linear curve are for its parameters, which the user sets.
  expect_length(priors(brms::nlf(lroot ~ a * root_day)), 0L)
  expect_identical(priors(lroot ~ s(root_day, k = 3)), c("Intercept", "sds"))
  expect_identical(priors(lroot ~ 1), "Intercept")
  expect_identical(priors(lroot ~ gp(root_day, k = 5)), "Intercept")
  expect_identical(priors(lroot ~ (1 | site)), "Intercept")
  expect_identical(priors(lroot ~ 0 + t2(root_day)), "sds")
  # A smooth with no penalty has no standard deviation.
  expect_identical(priors(lroot ~ s(root_day, k = 3, fx = TRUE)), "Intercept")
  expect_identical(
    priors(lroot ~ s(root_day, fx = TRUE) + s(site, bs = "re")),
    c("Intercept", "sds")
  )
})

test_that("a root curve with a covariate has one curve per value", {
  sdata <- curve_build(
    lroot ~ s(root_day, by = site, k = 3),
    fn = brms::make_standata
  )
  W <- 12L
  expect_identical(sdata$edt_C, 2L)
  # One block of window rows per site, after the three rows of individuals.
  expect_identical(sdata$N, 3L + 2L * W)
  expect_identical(dim(sdata$edt_grid), c(2L, W))
  expect_identical(as.vector(t(sdata$edt_grid)), 3L + seq_len(2L * W))
})

test_that("each stratum takes its own root curve in Stan and R", {
  skip_if_no_cmdstan()
  data <- curve_data(primary = "curve")
  data$site <- c("a", "b", "a")
  fam <- epidist::epidist_family(data, delays_family(attr(data, "delays")))
  form <- epidist::epidist_formula(
    data, fam, brms::bf(mu ~ 1, lroot ~ s(root_day, by = site, k = 3))
  )
  tdata <- suppressMessages(
    epidist::epidist_transform_data_model(data, fam, form)
  )
  W <- attr(data, "edt_W")
  expect_identical(sort(unique(tdata$edt_curve)), 1:2)
  withr::local_seed(5)
  lq <- toy_lroot(W, n = 2)
  dp <- toy_dpars(n = 1)
  prep <- mock_prep(tdata, dp)
  # The curve's level is removed by normalising, so it is shifted here.
  grid <- which(tdata$n == 0)
  lroot <- rep(0, nrow(tdata))
  lroot[grid] <- lq[cbind(tdata$edt_curve[grid], tdata$root_day[grid] + 1L)] +
    3
  prep$dpars$lroot <- matrix(lroot, 1)
  ll <- vapply(seq_len(nrow(tdata)), .edt_log_lik, numeric(1), prep = prep)
  fns <- compile_edt_functions(tdata)
  lpmf <- function(lq) {
    return(do.call(
      fns$tree_lpmf,
      edt_lpmf_args(tdata, c(dp, lroot = 0), lq = t(lq))
    ))
  }
  expect_equal(lpmf(lq), sum(ll), tolerance = 1e-10)
  # Rows on the other site's curve give another value.
  expect_false(isTRUE(all.equal(lpmf(lq[c(1, 1), ]), lpmf(lq))))
})

test_that("a fixed root curve is taken from an incidence curve", {
  days <- seq(as.Date("2024-12-30"), as.Date("2025-01-12"), by = "day")
  inc <- data.frame(date = days, incidence = exp(0.1 * seq_along(days)))
  data <- curve_data(root_curve = inc, date_min = as.Date("2025-01-01"))
  expect_identical(attr(data, "primary"), "curve")
  lq <- attr(data, "root_lq")
  expect_length(lq, 10L)
  expect_equal(sum(exp(lq)), 1, tolerance = 1e-12)
  expect_equal(diff(lq), rep(0.1, 9), tolerance = 1e-12)
  expect_false("root_day" %in% names(data))
  expect_false("lroot" %in% .edt_dpar_spec(data)$dpars)
  sdata <- epidist::epidist(
    data,
    formula = brms::bf(mu ~ 1), family = brms::lognormal(),
    fn = brms::make_standata
  )
  expect_identical(sdata$N, 3L)
  expect_equal(as.numeric(sdata$edt_lq), lq, tolerance = 1e-12)
  start <- as.Date("2025-01-01")
  expect_error(
    curve_data(root_curve = inc[-5, ], date_min = start), "every day"
  )
  inc$incidence[3] <- 0
  expect_error(curve_data(root_curve = inc, date_min = start), "positive")
  # The curve is the prior on the root date under `primary = "curve"`, so
  # it has its own argument rather than standing in for `primary`.
  expect_error(curve_data(primary = inc, date_min = start), "primary")
  expect_error(
    curve_data(primary = "uniform", root_curve = inc, date_min = start),
    "curve"
  )
})

test_that("log_lik reads the smooth root curve from the window rows", {
  data <- curve_data(primary = "curve")
  fam <- epidist::epidist_family(data, delays_family(attr(data, "delays")))
  form <- epidist::epidist_formula(data, fam, mu ~ 1)
  tdata <- epidist::epidist_transform_data_model(data, fam, form)
  W <- attr(data, "edt_W")
  withr::local_seed(4)
  lq <- toy_lroot(W, n = 2)
  prep <- mock_prep(tdata, toy_dpars())
  prep$dpars$lroot <- cbind(matrix(0, 2, nrow(tdata) - W), lq + 3)
  ll <- vapply(seq_len(nrow(tdata)), .edt_log_lik, numeric(2), prep = prep)
  expect_identical(ll[, nrow(tdata)], c(0, 0))
  pars <- .edt_row_pars(prep, 1L)
  expect_equal(pars$lroot, lq, tolerance = 1e-12)
  rw <- .edt_prep_row(1L, prep)
  up <- .edt_upward(rw)
  expect_equal(ll[, 1], up$loglik * rw$n, tolerance = 1e-12)
})

test_that("log_lik uses a fixed root curve", {
  days <- seq(as.Date("2025-01-01"), as.Date("2025-01-10"), by = "day")
  inc <- data.frame(date = days, incidence = exp(0.2 * seq_along(days)))
  data <- curve_data(root_curve = inc, date_min = as.Date("2025-01-01"))
  prep <- mock_prep(data, toy_dpars())
  pars <- .edt_row_pars(prep, 1L)
  expect_equal(
    pars$lroot, matrix(attr(data, "root_lq"), 2, 10, byrow = TRUE),
    tolerance = 1e-12
  )
  ll <- .edt_log_lik(1L, prep)
  rw <- .edt_prep_row(1L, prep)
  up <- .edt_upward(rw)
  expect_equal(ll, up$loglik, tolerance = 1e-12)
})

test_that("date draws drop the rows of the root window", {
  data <- curve_data(primary = "curve")
  fam <- epidist::epidist_family(data, delays_family(attr(data, "delays")))
  form <- epidist::epidist_formula(data, fam, mu ~ 1)
  tdata <- epidist::epidist_transform_data_model(data, fam, form)
  kept <- .edt_drop_window_rows(tdata)
  expect_identical(nrow(kept), 3L)
  expect_true(all(kept$n > 0))
  expect_identical(attr(kept, "edt_W"), attr(tdata, "edt_W"))
  expect_s3_class(kept, "epidist_tree_model")
  expect_identical(.edt_drop_window_rows(data), data)
})

# Data whose root window has `W` days, with a root on each.
short_window <- function(W, as_model = as_epidist_tree_model) {
  first <- as.Date("2025-01-01")
  onset <- first + rep_len(seq_len(W) - 1L, 24)
  return(suppressMessages(as_model(
    data.frame(
      onset,
      report = pmin(onset + 1, first + W - 1), site = rep(c("a", "b"), 12),
      stringsAsFactors = FALSE
    ), epidisttree_delays("onset", "report"),
    obs_date = first + W - 1, date_min = first, max_delay = 5
  )))
}

test_that("the default root curve has at most one basis function a day", {
  for (as_model in list(as_epidist_tree_model, as_epidist_tree_latent_model)) {
    for (W in c(4L, 5L, 7L, 8L, 12L)) {
      data <- short_window(W, as_model)
      expect_identical(attr(data, "edt_W"), W)
      sdata <- suppressMessages(epidist::epidist(
        data,
        formula = brms::bf(mu ~ 1), family = brms::lognormal(),
        fn = brms::make_standata
      ))
      # The basis functions, less the intercept.
      expect_identical(ncol(sdata$Xs_lroot), min(W, 8L) - 1L)
    }
  }
})

test_that("a refit without some people keeps the basis of a short window", {
  fit <- suppressMessages(epidist::epidist(
    short_window(5L),
    formula = brms::bf(mu ~ 1), family = brms::lognormal(), empty = TRUE
  ))
  expect_match(deparse1(fit$formula$pforms$lroot), "k = 5,", fixed = TRUE)
  # kfold() and reloo() set the counts of the people left out to zero. Here
  # they are everyone whose root is on day 5.
  people <- fit$data$n > 0
  day <- fit$data$edt_tref
  gone <- people & day == min(day[people])
  expect_true(any(gone))
  rows <- fit$data
  rows$n[gone] <- 0
  again <- refit(fit, rows, stanvars = fit$stanvars)
  expect_identical(sum(again$data$n), sum(fit$data$n[!gone]))
  before <- brms::standata(fit)
  after <- brms::standata(again)
  expect_identical(after$edt_W, before$edt_W)
  expect_identical(ncol(after$Xs_lroot), 4L)
  curve <- function(sdata) sdata$Xs_lroot[as.integer(sdata$edt_grid), ]
  expect_identical(qr(curve(after))$rank, 4L)
})

test_that("a window too short for a smooth falls back to the flat prior", {
  delays <- epidisttree_delays("onset", "report")
  ll <- data.frame(
    onset = as.Date("2025-01-01"), report = as.Date("2025-01-01")
  )
  expect_message(
    as_epidist_tree_model(ll, delays, max_delay = 1),
    "flat"
  )
  data <- suppressMessages(
    as_epidist_tree_model(ll, delays, max_delay = 1)
  )
  expect_identical(attr(data, "primary"), "uniform")
})

test_that("epidist_stancode() takes epidist's family and formula defaults", {
  data <- curve_data(primary = "curve")
  family <- epidist::epidist_family(data)
  formula <- epidist::epidist_formula(data, family, mu ~ 1)
  prepped <- epidist::epidist_transform_data_model(data, family, formula)
  out <- epidist::epidist_stancode(prepped)
  expect_s3_class(out, "stanvars")
  code <- paste(vapply(out, function(x) x$scode, character(1)), collapse = "\n")
  # The smooth root curve, which needs the formula.
  expect_match(code, "edt_lq", fixed = TRUE)
  expect_match(code, "primarycensored_sone_pmf_vectorized", fixed = TRUE)
  expect_identical(out, epidist::epidist_stancode(prepped, family, formula))
})

# The growth priors in a model's Stan code, and their scales in its data.
growth_priors <- function(lroot, ...) {
  code <- curve_build(lroot, fn = brms::make_stancode, ...)
  sdata <- curve_build(lroot, fn = brms::make_standata, ...)
  used <- regmatches(code, gregexpr("(?<=\\| 0, )edt_growth_sd_\\w+", code,
    perl = TRUE
  ))[[1]]
  return(unlist(unclass(sdata)[used]))
}

test_that("each term of the root curve that follows the day has a prior", {
  # The day itself changes by one a day.
  expect_equal(
    growth_priors(lroot ~ 0 + root_day), c(edt_growth_sd_root_day = 0.15),
    tolerance = 1e-12
  )
  # The level of a site's curve does not follow the day. Its slope adds to
  # the one all sites share, so its curve is the steepest and is scaled.
  expect_equal(
    growth_priors(lroot ~ site * root_day),
    c(edt_growth_sd_root_day = 0.15, edt_growth_sd_siteb_u3a_root_day = 0.15) /
      sqrt(2),
    tolerance = 1e-12
  )
  expect_named(
    growth_priors(lroot ~ s(root_day, by = site, k = 3)),
    c(
      "edt_growth_sd_sroot_day_u3a_sitea_1",
      "edt_growth_sd_sroot_day_u3a_siteb_1"
    )
  )
  expect_length(growth_priors(lroot ~ s(root_day, k = 4)), 1)
  expect_length(growth_priors(lroot ~ gp(root_day, k = 5)), 0)
})

test_that("the prior on growth is for the whole curve", {
  delays <- epidisttree_delays("onset", "report")
  start <- as.Date("2025-01-01")
  onset <- start + round(seq(0, 70, length.out = 90))
  model <- suppressMessages(as_epidist_tree_model(
    data.frame(
      onset,
      report = onset + rep(1:5, 18), site = rep(c("a", "b", "c"), 30),
      stringsAsFactors = FALSE
    ), delays,
    obs_date = Inf, date_min = start, max_delay = 10
  ))
  # The sd of growth on the steepest day of each curve.
  steepest <- function(lroot) {
    s <- unclass(suppressMessages(epidist::epidist(
      model,
      formula = brms::bf(mu ~ 1, lroot), family = brms::lognormal(),
      fn = brms::make_standata
    )))
    return(apply(s$edt_grid, 1, function(rows) {
      return(sqrt(max(diag(growth_prior_cov(s, rows)))))
    }))
  }
  curves <- list(
    lroot ~ root_day,
    lroot ~ s(root_day, k = 4, fx = TRUE),
    lroot ~ s(root_day, k = 8, fx = TRUE),
    lroot ~ s(root_day, k = 15, fx = TRUE),
    lroot ~ s(root_day, k = 4, bs = "cr", fx = TRUE),
    lroot ~ poly(root_day, 3),
    lroot ~ splines::ns(root_day, knots = max(root_day) * 1:2 / 3),
    lroot ~ cut(root_day, 4),
    lroot ~ root_day + poly(root_day, 2)
  )
  for (lroot in curves) {
    expect_equal(steepest(lroot), 0.15, tolerance = 1e-8)
  }
  # One curve per site gives each the same prior.
  by_site <- steepest(lroot ~ s(root_day, k = 4, fx = TRUE, by = site))
  expect_equal(by_site, rep(0.15, 3), tolerance = 1e-8)
  # A shared slope and one that sites add share it, so the first site, with
  # the shared slope alone, has less.
  added <- steepest(lroot ~ site * root_day)
  expect_equal(added, 0.15 * c(1 / sqrt(2), 1, 1), tolerance = 1e-8)
})

test_that("the growth prior is the same for any columns of the same curves", {
  days <- cbind(1:30)
  x <- cbind(poly(1:30, 5), sin(1:30 / 5))
  cov <- function(x, term = rep(1, ncol(x))) {
    chain <- .edt_growth_chain(diff(x), term)
    less <- diag(ncol(x)) - chain$on
    root <- diff(x) %*% solve(less, diag(chain$sd * chain$follows))
    return(tcrossprod(root))
  }
  want <- cov(x)
  expect_equal(max(diag(want)), 1, tolerance = 1e-10)
  mix <- withr::with_seed(1, matrix(stats::rnorm(36), 6))
  for (other in list(x[, 6:1], x %*% mix, sweep(x, 2, 10^(-2:3), "*"))) {
    expect_equal(cov(other), want, tolerance = 1e-7)
  }
  # The basis of a smooth, and its mirror image in time.
  smooth <- brms::make_standata(
    y ~ s(day, k = 8, fx = TRUE), data.frame(y = 0, day = 1:30)
  )$Xs
  expect_equal(cov(smooth[30:1, ]), cov(smooth), tolerance = 1e-7)
  # A column the others already give adds nothing, so it is fixed at zero.
  extra <- cbind(x, x[, 1] + 2 * x[, 3] + 5)
  expect_identical(.edt_growth_chain(diff(extra), rep(1, 7))$follows, c(
    rep(TRUE, 6), FALSE
  ))
  expect_equal(cov(extra), want, tolerance = 1e-7)
  # Terms that overlap each have their own prior and share the total.
  both <- cbind(days, x)
  both_cov <- cov(both, c(1, rep(2, 6)))
  expect_equal(max(diag(both_cov)), 1, tolerance = 1e-10)
  expect_equal(
    cov(both[, c(1, 7:2)], c(1, rep(2, 6))), both_cov,
    tolerance = 1e-7
  )
})

test_that("a factor of the day with a column for every level has a prior", {
  # The columns add up to one, so the last one adds nothing to the others.
  prior <- curve_build(
    lroot ~ 0 + cut(root_day, 3),
    fn = brms::brm, empty = TRUE
  )$prior
  prior <- prior$prior[
    prior$dpar == "lroot" & prior$class == "b" & nzchar(prior$coef)
  ]
  expect_length(prior, 3)
  expect_identical(sum(prior == "constant(0)"), 1L)
})

test_that("the growth prior follows brms where it centres the columns", {
  code <- function(lroot) curve_build(lroot, fn = brms::make_stancode)
  centred <- code(lroot ~ poly(root_day, 2))
  expect_match(centred, "vector[K_lroot - 1] edt_growth_on_", fixed = TRUE)
  for (curve in list(
    lroot ~ 0 + root_day + poly(root_day, 2),
    brms::lf(lroot ~ poly(root_day, 2), center = FALSE)
  )) {
    expect_match(code(curve), "vector[K_lroot] edt_growth_on_", fixed = TRUE)
  }
})

test_that("a user's prior on one column leaves the others with a prior", {
  own <- brms::set_prior(
    "normal(0, 9)",
    class = "b", coef = "sroot_day_2", dpar = "lroot"
  )
  prior <- curve_build(
    lroot ~ s(root_day, k = 4, fx = TRUE),
    fn = brms::brm, empty = TRUE, prior = own
  )$prior
  prior <- prior[
    prior$dpar == "lroot" & prior$class == "b" & nzchar(prior$coef),
  ]
  expect_identical(prior$prior, c(
    "normal(0, edt_growth_sd_sroot_day_1)", "normal(0, 9)",
    paste0(
      "normal(dot_product(edt_growth_on_sroot_day_3, bs_lroot), ",
      "edt_growth_sd_sroot_day_3)"
    )
  ))
})

test_that("a user's prior can be a multiple of the default growth prior", {
  own <- brms::set_prior(
    "normal(0, 2 * edt_growth_sd_sroot_day_1)",
    class = "b", coef = "sroot_day_1", dpar = "lroot"
  )
  code <- curve_build(
    lroot ~ s(root_day, k = 4),
    prior = own, fn = brms::make_stancode
  )
  expect_match(
    code, "bs_lroot[1] | 0, 2 * edt_growth_sd_sroot_day_1",
    fixed = TRUE
  )
  expect_match(code, "real edt_growth_sd_sroot_day_1;", fixed = TRUE)
})

test_that("a column that is level but for rounding has no growth prior", {
  days <- rbind(1:3, 4:6)
  x <- cbind(1e3 + c(0, 1e-12, 0, 0, 0, 0), c(0, 2, 3, 0, 0, 0), 0)
  changes <- .edt_growth_changes(x, days)
  expect_identical(changes[, 1], rep(0, 4))
  expect_identical(changes[, 2], c(2, 0, 1, 0))
  expect_identical(changes[, 3], rep(0, 4))
  expect_identical(nrow(.edt_growth_changes(x, matrix(1:2, 2))), 0L)
})

test_that("a user's prior on a term replaces the root curve's prior", {
  code <- curve_build(
    lroot ~ root_day,
    fn = brms::make_stancode,
    prior = brms::prior(
      normal(0, 0.1),
      class = "b", coef = "root_day", dpar = "lroot"
    )
  )
  expect_match(code, "normal_lpdf(b_lroot[1] | 0, 0.1)", fixed = TRUE)
  expect_no_match(code, "| 0, edt_growth_sd", fixed = TRUE)
})

test_that("a prior on every term says which keep their own", {
  whole <- brms::set_prior("normal(0, 0.1)", class = "b", dpar = "lroot")
  # brms warns of the same.
  build <- function() {
    return(suppressWarnings(
      curve_build(lroot ~ site * root_day, prior = whole)
    ))
  }
  expect_message(build(), "siteb:root_day", class = "epidisttree_growth_prior")
  expect_message(build(), "\"siteb\"", class = "epidisttree_growth_prior")
})

test_that("a special prior on the root curve says how to drop the others", {
  build <- function(prior) {
    return(curve_build(lroot ~ site * root_day, prior = prior))
  }
  for (special in c("horseshoe(1)", "R2D2()")) {
    shrink <- brms::set_prior(special, class = "b", dpar = "lroot")
    said <- tryCatch(build(shrink), error = conditionMessage)
    line <- regmatches(said, regexpr("set_prior\\([^)]*\\)[^)]*\\)", said))
    expect_match(line, "siteb:root_day", fixed = TRUE)
    # The line it gives works.
    blank <- eval(
      parse(text = line, keep.source = FALSE), asNamespace("brms")
    )
    expect_no_match(
      build(c(shrink, blank)), "\\| 0, edt_growth_sd|b_lroot\\[1\\] = 0"
    )
  }
})

test_that("a term that only moves a curve's level is fixed at zero", {
  fixed <- function(lroot, ...) {
    prior <- curve_build(lroot, fn = brms::brm, empty = TRUE, ...)$prior
    prior <- prior[prior$dpar == "lroot" & prior$class == "b", ]
    return(prior$coef[prior$prior == "constant(0)"])
  }
  expect_identical(fixed(lroot ~ site * root_day), "siteb")
  expect_identical(fixed(lroot ~ site + s(root_day, k = 3)), "siteb")
  expect_setequal(fixed(lroot ~ 0 + site + root_day), c("sitea", "siteb"))
  expect_identical(fixed(lroot ~ s(root_day, k = 3)), character(0))
  expect_identical(
    fixed(lroot ~ s(root_day, by = site, k = 3)), character(0)
  )
  own <- brms::set_prior(
    "normal(0, 2)",
    class = "b", coef = "siteb", dpar = "lroot"
  )
  expect_identical(fixed(lroot ~ site * root_day, prior = own), character(0))
})

test_that("update() keeps each growth prior with its own term", {
  build <- function(sites) {
    onset <- as.Date("2025-01-01") + 0:11
    x <- data.frame(
      onset = onset, report = onset + 1, site = rep_len(sites, 12)
    )
    return(suppressMessages(as_epidist_tree_model(
      x, epidisttree_delays("onset", "report"),
      obs_date = as.Date("2025-01-14"), date_min = as.Date("2025-01-01"),
      max_delay = 8
    )))
  }
  empty_fit <- function(prior = NULL) {
    return(suppressMessages(epidist::epidist(
      build(c("a", "b", "c")),
      formula = brms::bf(mu ~ 1, lroot ~ site * root_day),
      family = brms::lognormal(), prior = prior, empty = TRUE
    )))
  }
  refit <- function(sites, fit = empty_fit()) {
    rows <- build(sites)
    return(epidist::epidist_fit_args(
      rows, list(newdata = rows, backend = "cmdstanr"),
      family = fit$family, formula = fit$formula
    ))
  }
  # Site b has gone, so the columns of c move.
  fit <- empty_fit()
  gone <- refit(c("a", "c"), fit)
  prior <- fit$prior
  attr(prior, "allow_invalid_prior") <- TRUE
  code <- brms::make_stancode(
    fit$formula,
    data = gone$newdata, prior = prior, stanvars = gone$stanvars
  )
  expect_match(
    code, paste0(
      "b_lroot[3] | dot_product(edt_growth_on_sitec_u3a_root_day, b_lroot), ",
      "edt_growth_sd_sitec_u3a_root_day"
    ),
    fixed = TRUE
  )
  expect_no_match(code, "siteb", fixed = TRUE)
  # It is now the only column of its term, so its mean is zero.
  expect_identical(
    as.numeric(gone$stanvars$edt_growth_on_sitec_u3a_root_day$sdata),
    rep(0, 3)
  )
  expect_true("edt_growth_sd_sitec_u3a_root_day" %in% names(gone$stanvars))

  # Site d is new, so the fit has no prior for its terms.
  new <- c("a", "b", "d")
  expect_error(refit(new), "sited:root_day", fixed = TRUE)
  said <- tryCatch(refit(new), error = conditionMessage)
  expect_match(said, "epidist::epidist", fixed = TRUE)
  expect_no_match(said, "prior =", fixed = TRUE)
  # A prior of the user on every term covers it.
  whole <- brms::set_prior("normal(0, 0.1)", class = "b", dpar = "lroot")
  covered <- suppressWarnings(empty_fit(whole))
  expect_no_error(refit(new, fit = covered))
  # Also when that fit has been updated before.
  again <- refit(c("a", "c"), fit = covered)$family
  expect_true(.edt_whole_prior(again$edt_store$prior))
})

test_that("a non-linear root curve has no growth prior", {
  skip_on_cran()
  code <- suppressMessages(curve_build(nl_curves()$vector))
  expect_no_match(code, "edt_growth_sd", fixed = TRUE)
  expect_match(code, "edt_nlp_a", fixed = TRUE)
})

test_that("two terms of the root curve never share a name in Stan", {
  sites <- c("a.b", "a_b", "a b", "a_u2e_b", "a_", "a.", "\u5317", "\u4e0a")
  coefs <- c(paste0("site", sites), paste0("site", sites, ":root_day"))
  stan_names <- .edt_growth_name(coefs)
  expect_identical(anyDuplicated(stan_names), 0L)
  expect_match(stan_names, "^[A-Za-z][A-Za-z0-9_]*$")
  expect_no_match(stan_names, "__$")
  expect_identical(.edt_growth_name("sroot_day_1"), "edt_growth_sd_sroot_day_1")

  onset <- as.Date("2025-01-01") + 0:11
  data <- suppressMessages(as_epidist_tree_model(
    data.frame(
      onset = onset, report = onset + 1,
      site = rep_len(c("a", "a.b", "a_b", "\u5317", "\u4e0a"), 12)
    ),
    epidisttree_delays("onset", "report"),
    obs_date = as.Date("2025-01-14"), date_min = as.Date("2025-01-01"),
    max_delay = 8
  ))
  curves <- list(lroot ~ site * root_day, lroot ~ s(root_day, by = site))
  for (curve in curves) {
    expect_no_error(suppressMessages(epidist::epidist(
      data,
      formula = brms::bf(mu ~ 1, curve), family = brms::lognormal(),
      fn = brms::make_stancode
    )))
  }
})
