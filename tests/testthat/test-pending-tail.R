# An outcome still pending after many times the usual delay, with no wrong or
# missing dates allowed, so that only the delay's upper tail explains it.

# The log daily probabilities `p` of a delay and its log upper tail `s`, from
# 0 days, with the time of day of the first event uniform. `upper_tail` is the
# probability that the delay is longer than a number of days.
delay_tail <- function(upper_tail, days) {
  rule <- latent_gauss(40)
  upper <- vapply(seq_len(days), function(x) {
    return(sum(rule$w * upper_tail(pmax(x - rule$x, 0))))
  }, numeric(1))
  s <- upper - upper[days]
  total <- 1 - upper[days]
  return(list(
    p = log(c(total - s[1], -diff(s)) / total), s = log(s / total)
  ))
}

# Rows with a recorded chain of events and the next still pending, `gap` and 6
# days after the last record.
pending_rows <- function(parent, recorded, gap, last_contact, nodes) {
  day <- as.Date("2025-01-10")
  n <- length(parent)
  events <- letters[seq_len(n)]
  linelist <- as.data.frame(lapply(seq_len(n), function(e) {
    before <- 4 * (recorded - e)
    return(day + if (e <= recorded) 41 - c(gap, 6) - before else c(NA, NA))
  }), col.names = events)
  model_args <- list(
    linelist,
    with_families(
      epidisttree_delays(events[parent[-1]], events[-1]),
      epidisttree_family("lognormal")
    ),
    obs_date = day + 43, date_min = day - 15, max_delay = 60,
    primary = "uniform", quad_nodes = nodes
  )
  if (last_contact) {
    model_args[[1]]$contact <- day + 41
    model_args$last_contact <- "contact"
  }
  return(suppressMessages(suppressWarnings(
    do.call(as_epidist_tree_model, model_args)
  )))
}

test_that("a very long pending delay has the exact density on every route", {
  skip_if_no_cmdstan()
  sigma <- 0.2
  mu <- log(4) - sigma^2 / 2
  exact <- delay_tail(function(x) {
    return(stats::plnorm(x, mu, sigma, lower.tail = FALSE))
  }, 60)
  cases <- expand.grid(
    pathway = c("leaf", "chain", "two leaves", "long chain"),
    recorded = 1:4, last_contact = c(FALSE, TRUE), nodes = c(1L, 5L),
    stringsAsFactors = FALSE
  )
  parents <- list(
    leaf = 0:1, chain = 0:2, `two leaves` = c(0, 1, 1), `long chain` = 0:4
  )
  pending <- lengths(parents)[cases$pathway] - cases$recorded
  cases <- cases[pending > 0, ]
  for (i in seq_len(nrow(cases))) {
    case <- cases[i, ]
    parent <- parents[[case$pathway]]
    dat <- pending_rows(
      parent, case$recorded, 41, case$last_contact, case$nodes
    )
    dpars <- .edt_dpar_spec(dat)$dpars
    pars <- list(perror = 0, pmiss = 0)
    pars[grep("^mu", dpars, value = TRUE)] <- mu
    pars[grep("^sigma", dpars, value = TRUE)] <- sigma
    fns <- compile_edt_functions(dat)
    args <- edt_lpmf_args(dat, pars)
    found <- vapply(order(dat$edt_tobs), function(row) {
      args$w <- as.numeric(seq_len(nrow(dat)) == row)
      return(do.call(fns$tree_lpmf, args))
    }, numeric(1))
    # Days from the last record to the last day a record could be from. Both
    # leaves have been pending since the root.
    until <- if (case$last_contact) 0 else 2
    since <- c(6, 41) + until
    want <- exact$s[since + 1]
    if (case$pathway == "two leaves") {
      want <- if (case$recorded == 1) 2 * want else exact$s[since + 4 + 1]
    }
    expect_equal(
      diff(found), diff(want),
      tolerance = if (case$nodes == 1) 1e-8 else 1e-3,
      label = sprintf(
        "%s, %d recorded, last contact %s, %d nodes", case$pathway,
        case$recorded, case$last_contact, case$nodes
      )
    )
  }
})

test_that("a very long recorded delay has the exact density", {
  skip_if_no_cmdstan()
  day <- as.Date("2025-01-10")
  for (case in list(c(delay = 20, shape = 16), c(delay = 40, shape = 8))) {
    shape <- case[["shape"]]
    exact <- delay_tail(function(x) {
      return(stats::pgamma(x, shape, shape / 4, lower.tail = FALSE))
    }, 60)
    dat <- suppressMessages(as_epidist_tree_model(
      data.frame(onset = day, report = day + c(case[["delay"]], 4)),
      with_families(
        epidisttree_delays("onset", "report"), epidisttree_family("gamma")
      ),
      obs_date = day + 43, date_min = day, max_delay = 60, primary = "uniform"
    ))
    fns <- compile_edt_functions(dat)
    args <- edt_lpmf_args(
      dat, list(mu = 4, shape = shape, perror = 0, pmiss = 0)
    )
    found <- vapply(order(-data_dates(dat)[, 2]), function(row) {
      args$w <- as.numeric(seq_len(nrow(dat)) == row)
      return(do.call(fns$tree_lpmf, args))
    }, numeric(1))
    expect_equal(
      found[1] - found[2], exact$p[case[["delay"]] + 1] - exact$p[5],
      tolerance = 1e-6, label = paste("a delay of", case[["delay"]], "days")
    )
  }
})
