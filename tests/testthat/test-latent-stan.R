skip_if_no_cmdstan()

latent_data <- function() {
  return(as_epidist_tree_latent_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = 6L, obs_date = as.Date("2025-01-10"), primary = "uniform"
  ))
}

# A delay truncated at `D` with the given Stan-side density and cdf.
latent_weibull <- function(shape, scale, D) {
  z <- stats::pweibull(D, shape, scale)
  f <- function(x) {
    return(ifelse(x > 0 & x < D, stats::dweibull(x, shape, scale) / z, 0))
  }
  attr(f, "D") <- D
  return(f)
}

# The toy tree's delays at the values of `toy_dpars()`, as the reference
# takes them. Event 2 follows 1, 3 follows 1 and 4 follows 3.
latent_toy_dens <- function(D) {
  return(list(
    latent_lognormal(0.8, 0.5, D),
    latent_gamma(2, 1, D),
    latent_weibull(1.5, 2.5 / gamma(1 + 1 / 1.5), D)
  ))
}

test_that("the truncated delay density and cdf match R for each family", {
  data <- latent_data()
  fns <- compile_edt_functions(data)
  dp <- stan_dpars(data, toy_dpars(n = 1))
  D <- 8L
  dens <- latent_toy_dens(D)
  lnorm <- do.call(fns$epidisttree_latent_lnorm, c(
    list(i = 1L), dp, list(Dk = rep(D, 3))
  ))
  for (k in 1:3) {
    for (x in c(0.3, 1.7, 7.9)) {
      args <- c(
        list(k = k, i = 1L), dp, list(x = x, D = D, lnorm = lnorm[k])
      )
      expect_equal(
        do.call(fns$epidisttree_latent_dens, args), dens[[k]](x),
        tolerance = 1e-8
      )
      cdf <- stats::integrate(dens[[k]], 0, x)$value
      expect_equal(
        do.call(fns$epidisttree_latent_cum, args), cdf,
        tolerance = 1e-4
      )
    }
    expect_identical(do.call(fns$epidisttree_latent_dens, c(
      list(k = k, i = 1L), dp, list(x = 0, D = D, lnorm = lnorm[k])
    )), 0)
  }
})

# `latent_ref_given_u()` takes about half a minute a case, so its values
# are kept here. They are for the toy tree with times within the day of
# 0.3, 0.6, 0.2 and 0.8, errors of 0.1, missingness of 0.2, 0.3, 0.25 and
# 0.15, a root window of 8 days, a record seen at day 9 and a maximum delay
# of 20. Each row is the growth rate, the dates and the log-likelihood.
latent_reference_values <- function() {
  return(list(
    list(0, c(2, 3, 4, 6), -7.24942662471),
    list(0, c(2, NA, 4, 6), -6.91073972707),
    list(0, c(2, 3, 4, NA), -6.9100621931),
    list(0, c(NA, 3, 4, 6), -7.99613967207),
    list(0, c(NA, NA, 4, NA), -6.51282689228),
    list(0, c(2, NA, 4, NA), -6.56337615668),
    list(0.15, c(2, 3, 4, 6), -7.56504678248),
    list(0.15, c(2, NA, 4, 6), -7.22274191538)
  ))
}

test_that("epidisttree_latent_ll() matches the reference given the times", {
  data <- latent_data()
  fns <- compile_edt_functions(data)
  dp <- stan_dpars(data, toy_dpars(n = 1))
  lnorm <- do.call(fns$epidisttree_latent_lnorm, c(
    list(i = 1L), dp, list(Dk = rep(20L, 3))
  ))
  lags <- do.call(fns$epidisttree_latent_lags, c(
    list(i = 1L), dp, list(
      Dk = rep(20L, 3), lagmax = rep(20L, 3), lnorm = lnorm
    )
  ))
  tails <- do.call(fns$epidisttree_latent_tails, c(
    list(i = 1L), dp, list(Dk = rep(20L, 3), lnorm = lnorm, tend = 9L)
  ))
  for (cs in latent_reference_values()) {
    dates <- cs[[2]]
    got <- do.call(fns$epidisttree_latent_ll, c(
      list(
        day = as.integer(ifelse(is.na(dates), 0, dates)),
        frac = c(0.3, 0.6, 0.2, 0.8),
        rec = as.integer(!is.na(dates)), parent = c(0L, 1L, 1L, 3L),
        pdelay = c(0L, 1L, 2L, 3L), order = 1:4, i = 1L
      ),
      dp,
      list(
        Dk = rep(20L, 3), lnorm = lnorm, lag = lags, tails = tails,
        win = 8L, ewin = 8L, growth = cs[[1]], pe = rep(0.1, 4),
        pm = c(0.2, 0.3, 0.25, 0.15), pu = 1, kth = numeric(0),
        kwt = matrix(0, 0, 0), kw = 0L, wq = numeric(0), tcens = 8L,
        entry = 0L, tend = 9L
      )
    ))
    expect_equal(
      got, cs[[3]],
      tolerance = 1e-3,
      label = paste(cs[[1]], paste(dates, collapse = ","))
    )
  }
})

test_that("epidisttree_latent_conv() is the product with the days after", {
  fns <- compile_edt_functions(latent_data())
  q <- 3L
  dense <- function(lagk, ww, nb) {
    n_day <- ncol(ww)
    out <- matrix(0, q, n_day)
    for (d in seq_len(n_day)) {
      for (dd in 0:(nb - 1)) {
        if (d + dd <= n_day) {
          cols <- dd * q + seq_len(q)
          out[, d] <- out[, d] + lagk[, cols] %*% ww[, d + dd]
        }
      }
    }
    return(as.vector(out))
  }
  set.seed(5)
  n_day <- 30L
  base <- c(0.2, 0.3, 0.25)
  plateau <- matrix(base, q, n_day)
  bumps <- plateau
  bumps[, c(4, 5, 6, 20)] <- matrix(runif(q * 4), q)
  edge <- plateau
  edge[, c(1, 29, 30)] <- matrix(runif(q * 3), q)
  cases <- list(
    plateau = plateau, bumps = bumps, edge = edge,
    random = matrix(runif(q * n_day), q)
  )
  for (nb in c(1L, 4L, 10L, 30L)) {
    lagk <- matrix(runif(q * q * nb), q)
    for (nm in names(cases)) {
      expect_equal(
        fns$epidisttree_latent_conv(lagk, cases[[nm]], nb),
        dense(lagk, cases[[nm]], nb),
        tolerance = 1e-12, label = paste(nm, nb)
      )
    }
  }
})
