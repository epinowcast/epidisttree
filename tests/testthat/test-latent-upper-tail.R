# A range of a delay whose distribution function is close to 1 at its start,
# as for an outcome still pending after many times the usual delay.

# The log probability that a delay with the log upper tail `upper` is in
# (lo, hi), taken from the upper tail.
log_range <- function(upper, lo, hi) {
  return(upper(lo) + log1p(-exp(upper(hi) - upper(lo))))
}

test_that("a very long pending or unrecorded delay keeps its probability", {
  skip_if_no_cmdstan()
  d0 <- as.Date("2025-01-10")
  sigma <- 0.2
  mu <- log(4) - sigma^2 / 2
  upper <- function(x) {
    return(stats::plnorm(x, mu, sigma, lower.tail = FALSE, log.p = TRUE))
  }
  dens <- function(x) stats::dlnorm(x, mu, sigma, log = TRUE)
  row_diff <- function(linelist, delays, max_delay, pmiss) {
    dat <- suppressMessages(as_epidist_tree_latent_model(
      linelist, with_families(delays, epidisttree_family("lognormal")),
      obs_date = d0 + 41, date_min = d0 - 2, max_delay = max_delay,
      primary = "uniform"
    ))
    dpars <- .edt_dpar_spec(dat)$dpars
    pars <- list(perror = 0, pmiss = pmiss)
    pars[grep("^mu", dpars, value = TRUE)] <- mu
    pars[grep("^sigma", dpars, value = TRUE)] <- sigma
    fns <- compile_edt_functions(dat)
    at <- vapply(1:2, function(i) {
      return(latent_lpmf(fns, dat, stan_dpars(dat, pars), at = i))
    }, numeric(1))
    return(at[1] - at[2])
  }

  # Pending for 41.6 days, with the onset 0.4 of the way through its day, and
  # for 3.6 days.
  pending <- row_diff(
    data.frame(onset = d0 + c(0, 38), report = as.Date(c(NA, NA))),
    epidisttree_delays("onset", "report"), 60,
    pmiss = 0
  )
  expect_equal(
    pending, log_range(upper, 41.6, 60) - log_range(upper, 3.6, 60),
    tolerance = 1e-8
  )

  # An event with no date between two 40 days and 6 days apart, 0.4 of the way
  # through the range that its delays of at most 22 days allow.
  between <- row_diff(
    data.frame(
      onset = d0, hosp = as.Date(c(NA, NA)), death = d0 + c(40, 6)
    ),
    epidisttree_delays(c("onset", "hosp"), c("hosp", "death")), 22,
    pmiss = 0.1
  )
  exact <- function(gap) {
    lo <- max(0, gap - 22)
    hi <- min(gap, 22)
    prob <- log_range(upper, lo, hi)
    at <- stats::qlnorm(
      upper(lo) + log1p(-0.4 * exp(prob - upper(lo))), mu, sigma,
      lower.tail = FALSE, log.p = TRUE
    )
    return(prob + dens(gap - at))
  }
  expect_equal(between, exact(40) - exact(6), tolerance = 1e-8)
})

test_that("a range in the upper tail has the exact value and gradient", {
  skip_if_no_cmdstan()
  delays <- with_families(
    epidisttree_delays(
      rep("onset", 5), c("report", "hosp", "death", "test", "visit"),
      name = c("a", "b", "c", "d", "e")
    ),
    epidisttree_family(
      "lognormal",
      b = "gamma", c = "weibull", d = "exponential", e = "gengamma"
    )
  )
  day <- as.Date("2025-01-10")
  linelist <- data.frame(onset = day)
  linelist[c("report", "hosp", "death", "test", "visit")] <- day + 3
  data <- suppressMessages(as_epidist_tree_latent_model(
    linelist, delays,
    obs_date = day + 41, max_delay = 60, primary = "uniform"
  ))
  spec <- .edt_dpar_spec(data)
  fixed <- spec$dpars %in% names(.edt_fixed(data))
  dp <- stats::setNames(ifelse(fixed, "0.1", "[0.1]'"), spec$dpars)
  for (k in 1:5) {
    dp[spec$delay[[k]]] <- sprintf(
      "[x[%d]]'", seq_along(spec$delay[[k]])
    )
  }
  code <- paste(
    edt_functions_code(data),
    "data { int what; int k; real pos; real width; }",
    "parameters { vector[4] x; }",
    "model {",
    "  real lnorm = epidisttree_delay_lcdf_k(k, 1,", toString(dp), ", 60);",
    "  real hi = width > 0 ? x[4] + width : 60;",
    "  target += epidisttree_latent_delay_place(",
    "    k, 1,", toString(dp), ", pos, x[4], hi, 60, lnorm)[what];",
    "}",
    sep = "\n"
  )
  # Built with the primarycensored header, as `epidist()` builds a fit.
  model <- compile_cmdstan_model(
    code,
    user_header = primarycensored::pcd_stan_header()
  )
  # The value, and its derivatives by the parameters and the range's start.
  evaluate <- function(what, k, pos, width, x) {
    files <- tempfile(fileext = c(".json", ".json", ".csv"))
    on.exit(unlink(files))
    cmdstanr::write_stan_json(
      list(what = what, k = k, pos = pos, width = width), files[1]
    )
    cmdstanr::write_stan_json(list(params_r = matrix(x, 1)), files[2])
    status <- system2(model$exe_file(), shQuote(c(
      "log_prob", paste0("unconstrained_params=", files[2]), "data",
      paste0("file=", files[1]), "output", paste0("file=", files[3]),
      "sig_figs=17"
    )), stdout = FALSE, stderr = FALSE)
    if (status != 0) {
      return(rep(NA_real_, 5))
    }
    return(unlist(
      utils::read.csv(files[3], comment.char = "#")[1, ],
      use.names = FALSE
    ))
  }

  # Each family's log distribution function and its inverse, in either tail.
  gengamma <- function(x) {
    return(list(shape = 1 / x[3]^2, power = x[3] / x[2]))
  }
  families <- list(
    lognormal = list(
      x = c(1.3, 0.2, 0),
      p = function(q, x, low) {
        return(stats::plnorm(q, x[1], x[2], low, TRUE))
      },
      q = function(p, x) stats::qlnorm(p, x[1], x[2], FALSE, TRUE)
    ),
    gamma = list(
      x = c(4, 8, 0),
      p = function(q, x, low) {
        return(stats::pgamma(
          q, x[2], x[2] / x[1],
          lower.tail = low, log.p = TRUE
        ))
      },
      q = function(p, x) {
        return(stats::qgamma(
          p, x[2], x[2] / x[1],
          lower.tail = FALSE, log.p = TRUE
        ))
      }
    ),
    weibull = list(
      x = c(4, 2, 0),
      p = function(q, x, low) {
        return(stats::pweibull(q, x[2], x[1] / gamma(1 + 1 / x[2]), low, TRUE))
      },
      q = function(p, x) {
        wb_scale <- x[1] / gamma(1 + 1 / x[2])
        return(stats::qweibull(p, x[2], wb_scale, FALSE, TRUE))
      }
    ),
    exponential = list(
      x = c(1, 0, 0),
      p = function(q, x, low) stats::pexp(q, 1 / x[1], low, TRUE),
      q = function(p, x) stats::qexp(p, 1 / x[1], FALSE, TRUE)
    ),
    gengamma = list(
      x = c(1.3, 0.3, 0.5),
      p = function(q, x, low) {
        g <- gengamma(x)
        return(stats::pgamma(
          g$shape * exp(g$power * (log(q) - x[1])), g$shape,
          lower.tail = low, log.p = TRUE
        ))
      },
      q = function(p, x) {
        g <- gengamma(x)
        u <- stats::qgamma(p, g$shape, lower.tail = FALSE, log.p = TRUE)
        return(exp(x[1] + log(u / g$shape) / g$power))
      }
    )
  )
  # Just either side of where the model turns to the upper tail, then far
  # into it.
  tail_probs <- c(1.0001e-4, 0.9999e-4, 1e-8, 1e-13, 1e-20)
  for (k in seq_along(families)) {
    fam <- families[[k]]
    exact <- function(what, pos, width, x) {
      hi <- if (width > 0) x[4] + width else 60
      upper <- function(q) fam$p(q, x, FALSE)
      prob <- log_range(upper, x[4], hi)
      if (what == 2) {
        return(prob - fam$p(60, x, TRUE))
      }
      return(fam$q(upper(x[4]) + log1p(-pos * exp(prob - upper(x[4]))), x))
    }
    cases <- expand.grid(
      tail = tail_probs, width = c(0, 1), pos = c(0.05, 0.6), what = 1:2
    )
    for (i in seq_len(nrow(cases))) {
      case <- cases[i, ]
      x <- c(fam$x, fam$q(log(case$tail), fam$x))
      found <- evaluate(case$what, k, case$pos, case$width, x)
      n <- length(spec$delay[[k]])
      want <- vapply(c(seq_len(n), 4), function(j) {
        h <- 1e-4 * x[j] * c(-2, -1, 1, 2)
        at <- vapply(h, function(by) {
          y <- x
          y[j] <- y[j] + by
          return(exact(case$what, case$pos, case$width, y))
        }, numeric(1))
        return(sum(at * c(1, -8, 8, -1)) / (12 * h[3]))
      }, numeric(1))
      label <- sprintf(
        "%s, tail %g, width %g, position %g, %s", names(families)[k],
        case$tail, case$width, case$pos, c("lag", "log probability")[case$what]
      )
      expect_equal(
        found[1], exact(case$what, case$pos, case$width, x),
        tolerance = 1e-7, label = label
      )
      expect_equal(
        found[1 + c(seq_len(n), 4)], want,
        tolerance = 1e-5, label = paste("gradient of", label)
      )
    }
  }

  # A log probability too large for its differences to keep any digits gives no
  # density, and adds nothing to the gradient. One within that is still right.
  expect_identical(evaluate(2, 3, 0.6, 0, c(4, 30, 0, 45)), c(-Inf, rep(0, 4)))
  far <- evaluate(2, 4, 0.6, 0, c(0.05, 0, 0, 45))
  expect_equal(far, c(-900, 18000, 0, 0, -20), tolerance = 1e-10)
})
