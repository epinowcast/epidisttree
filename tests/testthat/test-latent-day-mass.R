# The probability of being in the line list for delays with much of their
# density near 0, in an outbreak seen until its last day.

# The study's tree, with a delay into admission and one out of it.
peaked_delays <- function(family) {
  return(with_families(
    epidisttree_delays(
      c("onset", "onset", "hosp"), c("report", "hosp", "death"),
      name = c("report", "hosp", "death")
    ),
    family
  ))
}

# The parameters of the three delays, with means of 4, 6 and 10 days, as the
# model takes them, and each delay's distribution functions in R.
peaked_case <- function(family, shape) {
  means <- c(4, 6, 10)
  first <- if (family == "lognormal") log(means) - shape^2 / 2 else means
  delays <- lapply(first, function(m) {
    return(switch(family,
      gamma = list(
        p = function(x) stats::pgamma(x, shape, shape / m),
        q = function(p) stats::qgamma(p, shape, shape / m)
      ),
      weibull = list(
        p = function(x) stats::pweibull(x, shape, m / gamma(1 + 1 / shape)),
        q = function(p) stats::qweibull(p, shape, m / gamma(1 + 1 / shape))
      ),
      lognormal = list(
        p = function(x) stats::plnorm(x, m, shape),
        q = function(p) stats::qlnorm(p, m, shape)
      )
    ))
  })
  second <- if (family == "lognormal") "sigma" else "shape"
  suffix <- c("", "hosp", "death")
  pars <- c(
    stats::setNames(as.list(first), paste0("mu", suffix)),
    stats::setNames(rep(list(shape), 3), paste0(second, suffix))
  )
  return(list(pars = pars, delays = delays))
}

# Nodes that crowd both ends of (0, 1), for functions with a corner there.
crowded_nodes <- function(q) {
  quad <- latent_gauss(q)
  x <- quad$x
  return(list(
    x = x^4 * (35 - 84 * x + 70 * x^2 - 20 * x^3),
    w = quad$w * 140 * x^3 * (1 - x)^3
  ))
}

# The probability of no record in continuous time, with a uniform root over
# `tend` days. The delay into admission is integrated over its quantiles, so
# its density is not used.
peaked_no_record <- function(delays, pmiss, tend, D) {
  cdf <- lapply(delays, function(d) {
    return(function(x) d$p(pmin(pmax(x, 0), D)) / d$p(D))
  })
  root <- crowded_nodes(40L)
  hosp <- crowded_nodes(80L)
  s <- as.vector(outer(root$x, seq_len(tend) - 1, "+"))
  admitted <- cdf[[2]](s)
  after_hosp <- vapply(seq_along(s), function(i) {
    x <- delays[[2]]$q(hosp$x * admitted[i] * delays[[2]]$p(D))
    return(sum(hosp$w * (1 - (1 - pmiss) * cdf[[3]](s[i] - x))))
  }, numeric(1))
  each <- pmiss * (1 - (1 - pmiss) * cdf[[1]](s)) *
    (1 - admitted + admitted * pmiss * after_hosp)
  return(sum(rep(root$w, tend) * each) / tend)
}

test_that("the chance of being listed is right for delays peaked at 0", {
  skip_if_no_cmdstan()
  tend <- 40L
  D <- 30L
  d0 <- as.Date("2025-01-01")
  cases <- data.frame(
    family = c("gamma", "gamma", "weibull", "lognormal", "gamma"),
    shape = c(0.5, 1, 0.7, 1.5, 4), stringsAsFactors = FALSE
  )
  for (j in seq_len(nrow(cases))) {
    case <- peaked_case(cases$family[j], cases$shape[j])
    model <- suppressMessages(as_epidist_tree_latent_model(
      data.frame(
        onset = d0, report = as.Date(NA), hosp = as.Date(NA),
        death = as.Date(NA)
      ),
      peaked_delays(cases$family[j]),
      obs_date = d0 + tend - 1L, date_min = d0, max_delay = D,
      primary = "uniform"
    ))
    st <- attr(model, "structure")
    for (pmiss in c(0.2, 0.5)) {
      got <- latent_no_record(
        model, st, stan_dpars(model, c(
          case$pars, list(perror = 0.05, pmiss = pmiss)
        )), tend, D, tend,
        pmiss = pmiss
      )
      want <- peaked_no_record(case$delays, pmiss, tend, D)
      # The error in the log density of 300 people.
      expect_lt(
        300 * abs(log1p(-got) - log1p(-want)), 0.05,
        label = paste(cases$family[j], cases$shape[j], pmiss)
      )
    }
  }
})
