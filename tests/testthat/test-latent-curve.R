skip_if_no_cmdstan()

# The density of the latent model with the times within the day of the
# recorded events integrated out, at fixed parameters, as the marginal
# model's density. The rows have one recorded event each, so the marginal
# model treats them exactly.
curve_rows <- function() {
  return(data.frame(
    onset = as.Date(c("2025-01-10", "2025-01-12", NA, NA)),
    report = as.Date(c(NA, NA, "2025-01-14", NA)),
    hosp = as.Date(c(NA, NA, NA, "2025-01-16")),
    site = factor(c("a", "b", "a", "b"))
  ))
}

curve_models <- function(formula, primary = "curve") {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  make <- function(f) {
    rows <- suppressMessages(f(
      curve_rows(), delays,
      obs_date = as.Date("2025-01-25"), max_delay = 10,
      date_min = as.Date("2025-01-01"), quad_nodes = 5L, primary = primary
    ))
    fit <- suppressMessages(suppressWarnings(epidist::epidist(
      rows,
      formula = formula, family = brms::lognormal(),
      backend = "cmdstanr", empty = TRUE
    )))
    mod <- cmdstanr::cmdstan_model(cmdstanr::write_stan_file(
      brms::stancode(fit),
      dir = tempdir()
    ))
    run <- suppressWarnings(mod$sample(
      data = brms::standata(fit), chains = 1, iter_warmup = 2,
      iter_sampling = 2, init = 0.3, refresh = 0, show_messages = FALSE
    ))
    return(list(mod = mod, fit = run, n = sum(fit$data$n > 0)))
  }
  return(list(
    marginal = make(as_epidist_tree_model),
    latent = make(as_epidist_tree_latent_model)
  ))
}

test_that("the latent model has the marginal density with a smooth curve", {
  for (by in c(FALSE, TRUE)) {
    formula <- if (isTRUE(by)) {
      brms::bf(mu ~ 1, lroot ~ s(root_day, k = 4, by = site))
    } else {
      brms::bf(mu ~ 1)
    }
    models <- curve_models(formula, "curve")
    vars <- models$latent$mod$variables()$parameters
    pars <- setdiff(names(vars), "edt_u")
    draws <- models$marginal$fit$draws(
      setdiff(pars, "primary_params"),
      format = "draws_matrix"
    )
    withr::local_seed(3)
    values <- lapply(pars, function(p) {
      cols <- colnames(draws)[
        colnames(draws) == p | startsWith(colnames(draws), paste0(p, "["))
      ]
      x <- if (length(cols) == 0) numeric(0) else as.numeric(draws[1, cols])
      if (startsWith(p, "zs_lroot") || p == "bs_lroot") {
        x <- stats::rnorm(length(x), sd = 0.3)
      }
      if (startsWith(p, "sds_lroot")) x <- rep(0.3, length(x))
      return(x)
    })
    names(values) <- pars
    marginal <- models$marginal$fit$log_prob(
      models$marginal$fit$unconstrain_variables(values),
      jacobian = FALSE
    )
    # One recorded event in each row, so one time within the day in each.
    q <- 8L
    nodes <- latent_gauss(q)
    n <- models$latent$n
    e <- 3L
    slot <- c(1L, 1L, 2L, 3L)
    grid <- expand.grid(rep(list(seq_len(q)), n))
    lp <- vapply(seq_len(nrow(grid)), function(r) {
      u <- matrix(0.5, n, e)
      for (i in seq_len(n)) u[i, slot[i]] <- nodes$x[grid[r, i]]
      w <- prod(nodes$w[unlist(grid[r, ])])
      v <- models$latent$fit$log_prob(
        models$latent$fit$unconstrain_variables(c(values, list(edt_u = u))),
        jacobian = FALSE
      )
      return(v + log(w))
    }, numeric(1))
    latent <- max(lp) + log(sum(exp(lp - max(lp))))
    expect_equal(latent, marginal, tolerance = 2e-3, label = paste("by", by))
  }
})

test_that("the latent initial times cover individuals, not window rows", {
  delays <- epidisttree_delays(c("onset", "onset"), c("report", "hosp"))
  data <- suppressMessages(as_epidist_tree_latent_model(
    curve_rows(), delays,
    obs_date = as.Date("2025-01-25"), max_delay = 10,
    date_min = as.Date("2025-01-01")
  ))
  fam <- epidist::epidist_family(data, family = brms::lognormal())
  form <- epidist::epidist_formula(data, fam, brms::bf(mu ~ 1))
  rows <- suppressMessages(
    epidist::epidist_transform_data_model(data, fam, form)
  )
  expect_gt(nrow(rows), sum(rows$n > 0))
  args <- epidist::epidist_fit_args(rows, list(chains = 1), fam, form)
  u <- args$init[[1]]$edt_u
  expect_identical(dim(u), c(sum(rows$n > 0), 3L))
})
