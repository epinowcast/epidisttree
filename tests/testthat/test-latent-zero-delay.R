# The density of one row for one case of each event, against a calculation in
# plain R. That places the times, works out their density in continuous time
# and multiplies by the determinant of a numerical Jacobian, so it does not
# depend on how the Stan code cancels the terms.

# Each family's distribution function, quantile and density in R, with the
# parameters of its `brms` family.
zero_delay_families <- list(
  lognormal = function(mu, sigma) {
    return(list(
      p = function(x) stats::plnorm(x, mu, sigma),
      q = function(p) stats::qlnorm(p, mu, sigma),
      d = function(x) stats::dlnorm(x, mu, sigma)
    ))
  },
  gamma = function(mu, shape) {
    return(list(
      p = function(x) stats::pgamma(x, shape, shape / mu),
      q = function(p) stats::qgamma(p, shape, shape / mu),
      d = function(x) stats::dgamma(x, shape, shape / mu)
    ))
  },
  weibull = function(mu, shape) {
    size <- mu / gamma(1 + 1 / shape)
    return(list(
      p = function(x) stats::pweibull(x, shape, size),
      q = function(p) stats::qweibull(p, shape, size),
      d = function(x) stats::dweibull(x, shape, size)
    ))
  },
  exponential = function(mu) {
    return(list(
      p = function(x) stats::pexp(x, 1 / mu),
      q = function(p) stats::qexp(p, 1 / mu),
      d = function(x) stats::dexp(x, 1 / mu)
    ))
  },
  # For `Q` above 0, `exp(Q * (log(x) - mu) / sigma)` is a gamma variable with
  # shape and rate `1 / Q^2`.
  gengamma = function(mu, sigma, Q) {
    k <- 1 / Q^2
    y <- function(x) exp(Q * (log(x) - mu) / sigma)
    return(list(
      p = function(x) stats::pgamma(y(x), k, k),
      q = function(p) exp(mu + sigma * log(stats::qgamma(p, k, k)) / Q),
      d = function(x) stats::dgamma(y(x), k, k) * y(x) * Q / (sigma * x)
    ))
  }
)

# Onset is the parent of report and hosp, and hosp is the parent of death, so
# the tree has a shared parent and a chain.
zero_delay_model <- function(families, dp) {
  delays <- with_families(
    epidisttree_delays(
      c("onset", "onset", "hosp"), c("report", "hosp", "death"),
      name = c("a", "oh", "hd")
    ),
    epidisttree_family(families[1], oh = families[2], hd = families[3])
  )
  latent <- suppressWarnings(suppressMessages(as_epidist_tree_latent_model(
    data.frame(
      onset = as.Date("2025-01-03"), report = as.Date(NA),
      hosp = as.Date(NA), death = as.Date(NA)
    ),
    delays,
    obs_date = as.Date("2025-01-06"), date_min = as.Date("2025-01-01"),
    max_delay = 9L, primary = "uniform"
  )))
  suffix <- c("", "oh", "hd")
  dists <- lapply(1:3, function(k) {
    make <- zero_delay_families[[families[k]]]
    value <- unname(dp[paste0(names(formals(make)), suffix[k])])
    return(do.call(make, value))
  })
  spec <- .edt_dpar_spec(latent)
  fixed <- spec$dpars %in% names(.edt_fixed(latent))
  code <- "
real zero_delay_branch(array[] int b, array[] int day, array[] int last,
                       array[] int rec, vector u, array[] int parent,
                       array[] int pdelay, array[] int order,
                       edt_dpars_decl, array[] int Dk, int win, int ewin,
                       vector pe, vector pm, int tend, int tcl) {
  matrix[1, 0] kcs = rep_matrix(0, 1, 0);
  return epidisttree_latent_branch(
    b, day, last, rec, u, u, parent, pdelay, order, 1, edt_dpars_pack, Dk,
    epidisttree_latent_lnorm(1, edt_dpars_pack, Dk), win, ewin, 0,
    rep_vector(0, 0), pe, pm, tend, tcl, 0, 1.0, rep_vector(0, 0),
    rep_matrix(0, 0, 0), kcs, 0
  );
}
"
  code <- gsub(
    "edt_dpars_decl",
    toString(paste(ifelse(fixed, "real", "vector"), spec$dpars)), code,
    fixed = TRUE
  )
  code <- gsub("edt_dpars_pack", toString(spec$dpars), code, fixed = TRUE)
  st <- .edt_delay_structure(delays)
  return(list(
    fns = compile_edt_functions(latent, extra = code), st = st,
    parent = as.integer(st$parent[1, ]), pdelay = as.integer(st$pdelay[1, ]),
    order = as.integer(st$order[1, ]), dists = dists,
    pars = stan_dpars(latent, c(dp, list(perror = 0.1, pmiss = 0.2))),
    most = 9L, win = 3L, tend = 4L
  ))
}

zero_delay_stan <- function(m, row, u) {
  n_e <- length(m$parent)
  return(do.call(m$fns$zero_delay_branch, c(
    list(
      b = row$b, day = row$day, last = row$last, rec = row$rec, u = u,
      parent = m$parent, pdelay = m$pdelay, order = m$order
    ),
    m$pars,
    list(
      Dk = rep(m$most, 3), win = m$win, ewin = m$tend, pe = rep(0.1, n_e),
      pm = rep(0.2, n_e), tend = m$tend, tcl = row$tcl
    )
  )))
}

zero_delay_up <- function(m, e) {
  out <- integer(0)
  while (e > 0L) {
    out <- c(out, e)
    e <- m$parent[e]
  }
  return(out)
}

# The events between two events of the tree, on the path that joins them.
zero_delay_between <- function(m, a, b) {
  up_a <- zero_delay_up(m, a)
  up_b <- zero_delay_up(m, b)
  join <- up_a[up_a %in% up_b][1]
  path <- c(
    up_a[seq_len(match(join, up_a))], up_b[seq_len(match(join, up_b))]
  )
  return(setdiff(path, c(a, b)))
}

# Whether each correct date is placed from its parent through the quantile of
# its delay. It is when an earlier correct date shares a day with it and no
# event on the path between the two has a correct date.
zero_delay_from_parent <- function(m, row) {
  right <- row$rec == 1L & row$b == 0L
  out <- rep(FALSE, length(right))
  at <- m$order[m$order > 0L]
  for (j in seq_along(at)) {
    e <- at[j]
    for (a in at[seq_len(j - 1L)]) {
      share <- row$day[e] <= row$last[a] && row$day[a] <= row$last[e]
      # Dates out of order have no density however they are placed.
      above <- a %in% zero_delay_up(m, e) && row$day[e] <= row$last[a]
      if (right[e] && right[a] && (share || above) &&
        !any(right[zero_delay_between(m, a, e)])) {
        out[e] <- TRUE
      }
    }
  }
  return(out)
}

# The time of each event at the positions `u`, or `NULL` where the row has no
# density.
zero_delay_times <- function(m, row, u) {
  right <- row$rec == 1L & row$b == 0L
  from_parent <- zero_delay_from_parent(m, row)
  times <- rep(NA_real_, length(u))
  own <- right & !from_parent
  times[own] <- (row$day + (row$last + 1 - row$day) * u)[own]
  low <- ifelse(from_parent, row$day, times)
  high <- ifelse(from_parent, row$last + 1, times)
  for (e in m$order[m$order > 0L]) {
    if (own[e]) next
    p <- m$parent[e]
    lo <- if (p > 0L) times[p] else 0
    hi <- if (p > 0L) times[p] + m$most else m$win
    if (right[e]) {
      lo <- max(lo, row$day[e])
      hi <- min(hi, row$last[e] + 1)
    } else {
      if (row$rec[e] == 1L) {
        hi <- min(hi, if (p > 0L) row$tcl else m$tend)
      } else if (row$b[e] == 0L) {
        hi <- min(hi, row$tcl)
      } else {
        lo <- max(lo, row$tcl)
        if (p == 0L) hi <- min(hi, m$tend)
      }
      for (cc in which(right)) {
        up <- zero_delay_up(m, cc)
        if (cc != e && e %in% up && !any(right[zero_delay_between(m, cc, e)])) {
          lo <- max(lo, low[cc] - m$most * (match(e, up) - 1))
          hi <- min(hi, high[cc])
        }
      }
    }
    if (hi <= lo) {
      return(NULL)
    }
    if (p == 0L || (row$rec[e] == 1L && !right[e])) {
      times[e] <- lo + (hi - lo) * u[e]
    } else {
      f <- m$dists[[m$pdelay[e]]]
      at <- f$p(c(lo, hi) - times[p])
      times[e] <- times[p] + f$q(at[1] + diff(at) * u[e])
    }
  }
  return(times)
}

# The log density of the times and the record in continuous time.
zero_delay_density <- function(m, row, times) {
  lp <- 0
  for (e in seq_along(times)) {
    p <- m$parent[e]
    if (p == 0L) {
      lp <- lp + log((times[e] >= 0 && times[e] < m$win) / m$win)
    } else {
      f <- m$dists[[m$pdelay[e]]]
      x <- times[e] - times[p]
      if (x <= 0 || x >= m$most) {
        return(-Inf)
      }
      lp <- lp + log(f$d(x) / f$p(m$most))
    }
    lp <- lp + if (row$rec[e] == 0L) {
      if (row$b[e] == 0L) log(0.2) else 0
    } else if (row$b[e] == 0L) {
      log(0.9) + log(0.8)
    } else {
      log(0.1) + log(0.8) - log(if (p > 0L) row$tcl else m$tend)
    }
  }
  return(lp)
}

zero_delay_direct <- function(m, row, u) {
  times <- zero_delay_times(m, row, u)
  if (is.null(times)) {
    return(-Inf)
  }
  lp <- zero_delay_density(m, row, times)
  if (is.infinite(lp)) {
    return(-Inf)
  }
  h <- 1e-6
  jacobian <- vapply(seq_along(u), function(j) {
    move <- replace(rep(0, length(u)), j, h)
    return((
      zero_delay_times(m, row, u + move) - zero_delay_times(m, row, u - move)
    ) / (2 * h))
  }, numeric(length(u)))
  return(lp + log(abs(det(jacobian))))
}

# A row with dates on the first days, some to a range of days, and one case
# for each event, so events often share a day.
zero_delay_row <- function(m) {
  n_e <- length(m$parent)
  day <- sample(0:1, n_e, TRUE)
  return(list(
    day = day, last = day + sample(0:1, n_e, TRUE, c(0.7, 0.3)),
    rec = as.integer(stats::runif(n_e) < 0.8),
    b = as.integer(stats::runif(n_e) < 0.25), tcl = sample(3:4, 1)
  ))
}

zero_delay_cases <- list(
  list(
    families = c("lognormal", "gamma", "weibull"),
    dp = list(
      mu = 0.5, sigma = 0.8, muoh = 2, shapeoh = 0.5, muhd = 2, shapehd = 0.6
    )
  ),
  list(
    families = c("gengamma", "exponential", "gamma"),
    dp = list(
      mu = 0.5, sigma = 0.9, Q = 1.4, muoh = 1.5, muhd = 2, shapehd = 1.8
    )
  )
)

test_that("each case's density is that of its times", {
  skip_if_no_cmdstan()
  withr::local_seed(733)
  for (case in zero_delay_cases) {
    m <- zero_delay_model(case$families, case$dp)
    values <- vapply(1:400, function(i) {
      one <- zero_delay_row(m)
      u <- stats::runif(length(m$parent), 0.05, 0.95)
      return(c(zero_delay_stan(m, one, u), zero_delay_direct(m, one, u)))
    }, numeric(2))
    some <- is.finite(values[2, ])
    expect_gt(sum(some), 100)
    expect_identical(is.finite(values[1, ]), some)
    expect_lt(max(abs(values[1, some] - values[2, some])), 1e-4)
  }
})

# Positions far out on the logit scale put a time very close to another. With
# the Jacobian of the logit, the scale the sampler moves on, no case's density
# may grow without limit there, whatever the shape.
test_that("the density has a limit when two events are at the same time", {
  skip_if_no_cmdstan()
  withr::local_seed(733)
  m <- zero_delay_model(
    c("weibull", "gamma", "gamma"),
    list(mu = 2, shape = 0.3, muoh = 2, shapeoh = 0.3, muhd = 2, shapehd = 0.3)
  )
  top <- vapply(1:4000, function(i) {
    one <- zero_delay_row(m)
    at <- stats::rnorm(length(m$parent), sd = 8)
    lp <- zero_delay_stan(m, one, stats::plogis(at))
    return(lp + sum(stats::dlogis(at, log = TRUE)))
  }, numeric(1))
  expect_false(anyNA(top))
  expect_gt(sum(is.finite(top)), 1000)
  expect_lt(max(top), 0)
})

# With one delay the marginal model is exact. With no wrong dates the only
# case has both dates right, on one day or on ranges of days that overlap.
test_that("a same-day delay with a shape below 1 is the marginal", {
  skip_if_no_cmdstan()
  for (family in c("gamma", "weibull")) {
    delay <- with_families(
      epidisttree_delays("onset", "report", name = "a"),
      epidisttree_family(family)
    )
    for (width in list(NULL, c(1L, 0L, 0L, 0L), c(0L, 2L, 0L, 0L))) {
      got <- latent_vs_marginal(
        delay, c(0L, 0L, NA, NA),
        list(mu = 2, shape = 0.5, perror = 0, pmiss = 0.2),
        win = 12L, q = 40L, width = width
      )
      expect_equal(got$latent, got$marginal, tolerance = 2e-3)
    }
  }
})

test_that("the gradient of a model with same-day events is right", {
  skip_if_no_cmdstan()
  d0 <- as.Date("2025-01-10")
  linelist <- data.frame(
    onset = d0 + c(0, 1, 2, NA, 2), report = d0 + c(0, 3, 2, 2, 2),
    hosp = d0 + c(0, NA, 3, 2, 4), death = d0 + c(0, 1, NA, 3, 4)
  )
  delays <- epidisttree_delays(
    c("onset", "onset", "hosp"), c("report", "hosp", "death")
  )
  latent <- suppressWarnings(suppressMessages(as_epidist_tree_latent_model(
    linelist, delays,
    obs_date = d0 + 6, date_min = d0 - 2, max_delay = 20, primary = "uniform"
  )))
  make <- function(fn) {
    return(suppressWarnings(suppressMessages(epidist::epidist(
      latent,
      formula = mu ~ 1, family = stats::Gamma("log"), fn = fn
    ))))
  }
  model <- cmdstanr::cmdstan_model(cmdstanr::write_stan_file(
    make(brms::make_stancode)
  ))
  sdata <- make(brms::make_standata)
  for (seed in 1:3) {
    at <- model$diagnose(data = unclass(sdata), seed = seed, init = 1)
    gradients <- at$gradients()
    expect_gt(nrow(gradients), 0)
    expect_lt(
      max(abs(gradients$error) / pmax(1, abs(gradients$model))), 1e-3
    )
  }
  # Short delays with a small shape. The search for the quantile can step to a
  # lag where the distribution function rounds to 1.
  values <- expand.grid(mean = c(0.05, 0.2, 1), shape = c(0.15, 0.35, 0.6))
  for (i in seq_len(nrow(values))) {
    init <- list(
      Intercept_muhosp = log(values$mean[i]),
      Intercept_shapehosp = log(values$shape[i])
    )
    at <- model$diagnose(
      data = unclass(sdata), seed = 1, init = list(init)
    )
    gradients <- at$gradients()
    expect_gt(nrow(gradients), 0)
    expect_true(all(is.finite(gradients$model)))
    expect_lt(
      max(abs(gradients$error) / pmax(1, abs(gradients$model))), 1e-3
    )
  }
})
