skip_if_no_cmdstan()

latent_data <- function(nodes = 5L) {
  return(as_epidist_tree_latent_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = 6L, obs_date = as.Date("2025-01-10"), primary = "uniform",
    quad_nodes = nodes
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

# The probability that the toy tree leaves no record, in continuous time from
# the definition of the model. `root` is the density of the root's time over
# `win` days and `after` the probability that it is at or after `tend`.
# `pending` is whether each event can fall at or after `tend`. `pm` and
# `pending` are named by event.
no_record_direct <- function(pm, pending, root, win, after, D, tend) {
  dens <- latent_toy_dens(D)
  cdfs <- list(
    function(x) stats::plnorm(x, 0.8, 0.5),
    function(x) stats::pgamma(x, 2, 1),
    function(x) stats::pweibull(x, 1.5, 2.5 / gamma(1 + 1 / 1.5))
  )
  cdf <- function(k, x) cdfs[[k]](pmin(x, D)) / cdfs[[k]](D)
  int <- function(f, lower, upper) {
    return(stats::integrate(f, lower, upper, rel.tol = 1e-9)$value)
  }
  # An event with no children, given the time of its parent.
  leaf <- function(e, k, t) {
    before <- cdf(k, tend - t)
    return(pm[[e]] * before + pending[[e]] * (1 - before))
  }
  hosp <- Vectorize(function(t) {
    before <- int(
      function(s) dens[[2]](s - t) * pm[["hosp"]] * leaf("death", 3, s),
      t, tend
    )
    return(before + pending[["hosp"]] * (1 - cdf(2, tend - t)))
  })
  days <- vapply(seq_len(min(win, tend)), function(day) {
    return(int(
      function(t) root(t) * pm[["onset"]] * leaf("report", 1, t) * hosp(t),
      day - 1, day
    ))
  }, numeric(1))
  return(sum(days) + pending[["onset"]] * after)
}

test_that("epidisttree_latent_no_record() matches the direct calculation", {
  # The gap falls fourfold for each doubling of the nodes. It is up to 1e-2
  # on 5 nodes and 9e-4 on 20.
  data <- latent_data(nodes = 20L)
  st <- attr(data, "structure")
  dp <- stan_dpars(data, toy_dpars(n = 1))
  D <- 8L
  tend <- 6L
  pm <- c(onset = 0.2, report = 0.3, hosp = 0.25, death = 0.15)
  # The curve goes on for three days after the end of the record.
  wq <- c(1, 3, 2, 5, 4, 2, 3, 6, 1) / 27
  roots <- list(
    flat = list(
      args = list(win = 5L), dens = function(t) rep(1 / 5, length(t))
    ),
    growth = list(
      args = list(win = 5L, growth = 0.15),
      dens = function(t) 0.15 * exp(0.15 * t) / expm1(0.15 * 5)
    ),
    curve = list(
      args = list(win = 9L, wq = wq), dens = function(t) wq[floor(t) + 1]
    )
  )
  # The entry event and the events before it have happened by `tend`. Report
  # is one delay after the root and death is two.
  before <- list(
    none = character(0), report = c("onset", "report"),
    death = c("onset", "hosp", "death")
  )
  for (entry in names(before)) {
    pending <- stats::setNames(!names(pm) %in% before[[entry]], names(pm))
    for (nm in names(roots)) {
      root <- roots[[nm]]
      got <- do.call(latent_no_record, c(
        list(
          data, st, dp,
          D = D, tend = tend, pmiss = pm[st$events],
          entry = match(entry, st$events, nomatch = 0L)
        ),
        root$args
      ))
      want <- no_record_direct(
        pm, pending, root$dens, root$args$win,
        if (nm == "curve") sum(wq[7:9]) else 0, D, tend
      )
      expect_equal(
        got / want, 1,
        tolerance = 1e-3, label = paste(nm, "entry", entry)
      )
    }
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
