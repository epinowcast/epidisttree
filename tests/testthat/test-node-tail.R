# Delays much longer than usual, for events whose time within the day is
# integrated over nodes.

test_that("the delay probabilities between nodes keep a far upper tail", {
  nodes <- .edt_node_weights(5L)
  half <- nodes$glw / 8
  days <- 60L
  sigma <- 0.2
  families <- list(
    lognormal = list(
      dpars = list(mu = log(4) - sigma^2 / 2, sigma = sigma),
      upper = function(x) {
        return(stats::plnorm(
          x, log(4) - sigma^2 / 2, sigma,
          lower.tail = FALSE
        ))
      }
    ),
    gamma = list(
      dpars = list(mu = 4, shape = 8),
      upper = function(x) stats::pgamma(x, 8, 2, lower.tail = FALSE)
    ),
    gengamma = list(
      dpars = list(mu = 1.3, sigma = 0.4, Q = 0.5),
      upper = function(x) {
        size <- exp(1.3) * 0.25^0.8
        return(stats::pgamma(
          (pmax(x, 0) / size)^1.25, 4,
          lower.tail = FALSE
        ))
      }
    )
  )
  # The time of a parent that is not at a node is uniform over its day.
  day <- latent_gauss(40)
  lags <- c(5, 21, 41)
  for (name in names(families)) {
    fam <- families[[name]]
    for (parent in c(TRUE, FALSE)) {
      for (child in c(TRUE, FALSE)) {
        if (!parent && !child) next
        kern <- .edt_qkernel(name, fam$dpars, days, nodes, parent, child)
        # Parent node 2 and child node 4, where there are nodes.
        found <- kern[1, lags, if (parent) 2 else 1, if (child) 4 else 1]
        from <- if (parent) nodes$u[2] else day$x
        weight <- if (parent) 1 else day$w
        between <- function(ends) {
          return(vapply(lags - 1, function(lag) {
            return(sum(weight * (
              fam$upper(lag + ends[1] - from) -
                fam$upper(lag + ends[2] - from)
            )))
          }, numeric(1)))
        }
        exact <- between(0:1)
        if (child) {
          # The nodes share out the day.
          near <- vapply(1:5, function(j) {
            return(between(nodes$u[j] + c(-1, 1) * half[j]))
          }, numeric(length(lags)))
          exact <- exact * near[, 4] / rowSums(near)
        }
        # The kernel is divided by a sum that differs from 1 by the delays cut
        # off, so lags are compared with the first.
        expect_equal(
          log(found / found[1]), log(exact / exact[1]),
          tolerance = 1e-7,
          label = sprintf("%s, parent %s, child %s", name, parent, child)
        )
      }
    }
  }
})

# Two people with lognormal delays of mean 4 days and a log sd of 0.2: one
# whose middle event is unrecorded between records `gap` days apart, and one
# with only the first event, `gap` days ago.
node_person <- function(case, gap, latent = FALSE) {
  day <- as.Date("2025-01-10")
  none <- as.Date(NA)
  middle <- case == "middle"
  inputs <- list(
    data.frame(a = day, b = none, c = if (middle) day + gap else none),
    with_families(
      epidisttree_delays(c("a", "b"), c("b", "c")),
      epidisttree_family("lognormal")
    ),
    obs_date = day + if (middle) 60 else gap, date_min = day - 2,
    max_delay = if (middle) 22 else 60, primary = "uniform", quad_nodes = 5
  )
  model <- if (latent) as_epidist_tree_latent_model else as_epidist_tree_model
  return(suppressWarnings(suppressMessages(do.call(model, inputs))))
}

test_that("dates are drawn and predicted for a very long delay", {
  withr::local_options(epidisttree.stan_log_lik = FALSE)
  for (latent in c(TRUE, FALSE)) {
    for (case in c("middle", "pending")) {
      label <- paste(if (latent) "latent," else "marginal,", case)
      fit <- made_up_fit(
        node_person(case, if (case == "middle") 40 else 38, latent),
        brms::bf(mu ~ 1, perror = 0, pmiss = 0.1),
        ndraws = 20L
      )
      draws <- fit$fit@sim$samples[[1]]
      sds <- grepl("sigma.*Intercept", names(draws))
      means <- grepl("Intercept", names(draws), fixed = TRUE) & !sds
      draws[sds] <- list(rep(log(0.2), 20))
      draws[means] <- list(rep(log(4) - 0.02, 20))
      fit$fit@sim$samples[[1]] <- draws
      withr::local_seed(1)
      dates <- suppressMessages(epidisttree_date_draws(fit))
      expect_false(anyNA(dates$date), label = label)
      predicted <- suppressMessages(epidisttree_predicted_draws(fit))
      expect_false(all(is.na(predicted$.prediction)), label = label)
      expect_true(all(is.finite(brms::log_lik(fit))), label = label)
    }
  }
})

test_that("the Stan delay probabilities between nodes match the R ones", {
  skip_if_no_cmdstan()
  dat <- node_person("middle", 40)
  fns <- compile_edt_functions(dat)
  nodes <- .edt_node_weights(5L)
  days <- 60L
  # The parameters of each family in primarycensored's form.
  families <- list(
    lognormal = list(list(log(4) - 0.02, 0.2), c(log(4) - 0.02, 0.2)),
    gamma = list(list(4, 8), c(8, 2)),
    weibull = list(list(4, 3), c(3, 4 / gamma(4 / 3))),
    exponential = list(list(1), 1),
    gengamma = list(list(1.3, 0.2, 0.5), c(2.5, 0.25^0.4 * exp(1.3), 4))
  )
  for (name in names(families)) {
    id <- primarycensored::pcd_stan_dist_id(name)
    for (parent in c(TRUE, FALSE)) {
      # Only these have an upper tail in primarycensored with the parent's
      # time integrated out.
      if (!parent && name %in% c("exponential", "gengamma")) next
      for (child in c(TRUE, FALSE)) {
        if (!parent && !child) next
        want <- .edt_qkernel(
          name, families[[name]][[1]], days, nodes, parent, child
        )[1, , if (parent) 2 else 1, if (child) 4 else 1]
        got <- stan_node_kernel(
          fns, days, id, families[[name]][[2]],
          if (parent) nodes$u[2] else -1, nodes, as.integer(child)
        )[, if (child) 4 else 1]
        seen <- want > 1e-280
        expect_true(all(got[seen] > 0))
        expect_equal(
          log(got[seen]), log(want[seen]),
          tolerance = 1e-7,
          label = sprintf("%s, parent %s, child %s", name, parent, child)
        )
      }
    }
  }
})

test_that("the probabilities of a day's nodes have a gradient near 0", {
  skip_if_no_cmdstan()
  # A child at a node just after its parent's has almost no probability on the
  # first day when the delay is narrow. Its square is then below the smallest
  # number a double can hold.
  dat <- node_person("middle", 8)
  log_sigma <- seq(-2.8, -1.4, by = 0.1)
  days <- 7L
  code <- paste(
    edt_functions_code(dat),
    "data { int n; int days; }",
    "transformed data { matrix[5, 2] nodes = epidisttree_quad_nodes(); }",
    "parameters { real mu; vector[n] log_sigma; }",
    "model {",
    "  for (i in 1:n) {",
    "    for (from in 4:5) {",
    "      array[2] matrix[days, 5] kern;",
    "      for (child in 0:1) {",
    "        kern[child + 1] = epidisttree_node_kernel(",
    "          days, 1, {mu, exp(log_sigma[i])}, 1, rep_array(0.0, 0),",
    "          nodes[from, 1], nodes[:, 1], nodes[:, 2], child",
    "        );",
    "      }",
    "      target += sum(",
    "        epidisttree_share_days(kern[2], kern[1][:, 1])[:, 4]",
    "      );",
    "    }",
    "  }",
    "}",
    sep = "\n"
  )
  model <- compile_cmdstan_model(
    code,
    user_header = primarycensored::pcd_stan_header()
  )
  # A gradient that is not finite stops `diagnose()`.
  gradients <- model$diagnose(
    data = list(n = length(log_sigma), days = days), seed = 1, error = 1e6,
    init = list(list(mu = log(2), log_sigma = log_sigma))
  )$gradients()$model
  nodes <- .edt_node_weights(5L)
  share <- function(log_sigma) {
    dpars <- list(mu = log(2), sigma = exp(log_sigma))
    kern <- .edt_qkernel("lognormal", dpars, days, nodes, TRUE, TRUE)
    return(sum(kern[1, , 4:5, 4]))
  }
  step <- 1e-5
  slope <- vapply(log_sigma, function(x) {
    return((share(x + step) - share(x - step)) / (2 * step))
  }, numeric(1))
  expect_equal(gradients[-1], slope, tolerance = 1e-6)
})

test_that("an unrecorded event between far apart records has a density", {
  skip_if_no_cmdstan()
  log_lik <- vapply(c(40, 8), function(gap) {
    dat <- node_person("middle", gap)
    dpars <- .edt_dpar_spec(dat)$dpars
    pars <- list(perror = 0, pmiss = 0.1)
    pars[grep("^mu", dpars, value = TRUE)] <- log(4) - 0.02
    pars[grep("^sigma", dpars, value = TRUE)] <- 0.2
    fns <- compile_edt_functions(dat)
    prep <- mock_prep(dat, pars)
    r <- .edt_node_pathways(.edt_prep_row(1L, prep), prep)
    r <- .edt_upward(r$rows[[r$set]])$loglik
    stan <- do.call(fns$tree_lpmf, edt_lpmf_args(dat, pars))
    expect_equal(stan, r, tolerance = 1e-7)
    return(stan)
  }, numeric(1))
  # Each delay is in days within 22, so the sum over the times of the three
  # events is close to an integral.
  dens <- function(x) stats::dlnorm(x, log(4) - 0.02, 0.2)
  rule <- latent_gauss(8)
  between <- vapply(c(40, 8), function(gap) {
    lags <- outer(gap + rule$x, rule$x, "-")
    inner <- vapply(lags, function(lag) {
      return(stats::integrate(function(x) {
        return(dens(x) * dens(lag - x))
      }, max(0, lag - 22), min(lag, 22), rel.tol = 1e-9, abs.tol = 0)$value)
    }, numeric(1))
    return(sum(outer(rule$w, rule$w) * inner))
  }, numeric(1))
  expect_equal(diff(log_lik), diff(log(between)), tolerance = 0.15)
})
