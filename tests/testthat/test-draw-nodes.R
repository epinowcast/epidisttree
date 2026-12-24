# The draws of dates of a fit with `quad_nodes` above one, where an event's
# delays share its time within the day. They are checked against people
# simulated in continuous time, weighted by the probability of the records
# given their true times.

day <- function(x) as.Date("2025-01-01") + x

# Delays from onset to report and admission, and from admission to an outcome
# that differs by pathway when `open`.
node_delays <- function(open) {
  if (!open) {
    return(epidisttree_delays(
      c("onset", "onset", "admit"), c("report", "admit", "death")
    ))
  }
  return(epidisttree_delays(
    c("onset", "onset", "admit", "admit"),
    c("report", "admit", "death", "exit"),
    pathway = list(c("dead", "alive"), c("dead", "alive"), "dead", "alive")
  ))
}

node_obs <- 14

# Log means and log sds of the delays to each event.
node_mu <- c(report = 0.2, admit = 0.1, death = 0.2, exit = 0.9)
node_sd <- c(report = 0.3, admit = 0.3, death = 0.3, exit = 0.4)

# A fit to `copies` people with each of the `records`, with draws that are all
# alike.
node_fit <- function(records, open = FALSE, error = "uniform", nodes = 5L,
                     make = as_epidist_tree_model, copies = 10L, ...) {
  ll <- do.call(rbind, lapply(records, as.data.frame))
  ll <- ll[rep(seq_along(records), each = copies), ]
  ll[] <- lapply(ll, function(x) day(as.numeric(x)))
  if (open) ll$pathway <- NA_character_
  # The fit sorts its rows, so the draws are matched to a record by `id`.
  ll$id <- paste(rep(seq_along(records), each = copies), seq_len(copies))
  model_data <- suppressMessages(suppressWarnings(make(
    ll, node_delays(open),
    obs_date = day(node_obs), date_min = day(0), max_delay = 12,
    primary = "uniform", quad_nodes = nodes, id = "id",
    pathway = if (open) "pathway", ...
  )))
  fit <- suppressMessages(suppressWarnings(epidist::epidist(
    model_data,
    formula = brms::bf(mu ~ 1),
    family = epidisttree_family(brms::lognormal(), error = error),
    empty = TRUE
  )))
  fit <- add_made_up_draws(fit, seed = 1, ndraws = 500L)
  at <- fit$fit@sim$samples[[1]]
  values <- node_values(names(at))
  fit$fit@sim$samples[[1]] <- Map(
    function(x, v) rep(v, length(x)), at, values
  )
  return(list(fit = fit, data = model_data))
}

# The value of each parameter by its name in the fit.
node_values <- function(vars) {
  return(vapply(vars, function(v) {
    if (grepl("perror", v, fixed = TRUE)) {
      return(stats::qlogis(0.1))
    }
    if (grepl("pmiss", v, fixed = TRUE)) {
      return(stats::qlogis(0.3))
    }
    if (grepl("errorscale", v, fixed = TRUE)) {
      return(log(2))
    }
    if (grepl("ppath", v, fixed = TRUE)) {
      return(0)
    }
    to <- names(node_mu)[vapply(names(node_mu), grepl, NA, x = v)]
    # A delay is named after both of its events, the later one last.
    to <- if (length(to) == 0) "report" else to[length(to)]
    if (grepl("sigma", v, fixed = TRUE)) {
      return(log(node_sd[[to]]))
    }
    if (grepl("Intercept", v, fixed = TRUE)) {
      return(node_mu[[to]])
    }
    return(0)
  }, numeric(1)))
}

# Simulated times of `n` people and the weight of each given the records.
simulated_people <- function(records, open = FALSE, error = "uniform",
                             entry = "onset", contact = node_obs, n = 6e5) {
  onset <- stats::runif(n, 0, node_obs + 1)
  delay_to <- function(to) stats::rlnorm(n, node_mu[[to]], node_sd[[to]])
  admit <- onset + delay_to("admit")
  report <- onset + delay_to("report")
  true <- list(onset = onset, report = report, admit = admit)
  dead <- if (open) stats::runif(n) < 0.5 else rep(TRUE, n)
  true$death <- ifelse(dead, admit + delay_to("death"), NA)
  if (open) true$exit <- ifelse(dead, NA, admit + delay_to("exit"))
  true <- lapply(true, floor)
  w <- rep(1, n)
  for (e in names(true)) {
    u <- true[[e]]
    y <- records[[e]]
    last <- if (e == entry) node_obs else contact
    p <- if (is.na(y)) {
      ifelse(u <= last, 0.3, as.numeric(e != entry | u <= node_obs))
    } else {
      # A wrong date is on a day of the study up to `last`.
      days <- 0:last
      wrong <- if (error == "uniform") {
        rep(1 / length(days), length(days))
      } else {
        vapply(days, function(x) {
          size <- exp(-abs(days - x) / 2) * (days != x)
          return(size[days == y] / sum(size))
        }, numeric(1))
      }
      0.7 * (0.9 * (u == y) + 0.1 * c(wrong, 0)[pmin(u, last + 1) + 1]) *
        (u <= last)
    }
    # An event the pathway lacks has no date.
    w <- w * ifelse(is.na(u), as.numeric(is.na(y)), p)
  }
  return(list(true = true, w = w / sum(w), onset = onset))
}

# The largest difference in the probability of any day of any event between
# the draws of dates of the `k`-th of the records and the simulated people.
largest_gap <- function(draws, k, people, copies = 10L) {
  draws <- draws[startsWith(as.character(draws$id), paste0(k, " ")), ]
  n <- copies * max(draws$.draw)
  gaps <- vapply(names(people$true), function(e) {
    u <- people$true[[e]]
    got <- as.numeric(draws$date[draws$event == e] - day(0))
    days <- 0:40
    want <- vapply(days, function(x) sum(people$w[which(u == x)]), numeric(1))
    have <- vapply(days, function(x) sum(got == x, na.rm = TRUE) / n, 1)
    return(max(abs(want - have)))
  }, numeric(1))
  return(max(gaps))
}

expect_simulated_dates <- function(fit, records, open = FALSE,
                                   error = "uniform", entry = "onset",
                                   draw = epidisttree_date_draws) {
  draws <- suppressWarnings(draw(fit$fit, fit$data))
  for (k in seq_along(records)) {
    contact <- records[[k]]$contact %||% node_obs
    people <- simulated_people(records[[k]], open, error, entry, contact)
    expect_lt(largest_gap(draws, k, people), 0.025)
  }
  return(invisible(fit))
}

test_that("draws use the nodes for one pathway and a last contact", {
  skip_on_cran()
  withr::local_seed(1)
  records <- list(
    list(onset = NA, report = 6, admit = NA, death = 7, contact = node_obs),
    list(onset = 5, report = 6, admit = NA, death = 7, contact = node_obs),
    list(onset = NA, report = 6, admit = NA, death = NA, contact = 7)
  )
  fit <- node_fit(records, last_contact = "contact")
  expect_simulated_dates(fit, records)

  # Projected draws, and new dates from the onset, for the first person.
  fit$data <- fit$data[startsWith(fit$data$.id, "1 "), ]
  expect_simulated_dates(fit, records[1], draw = epidisttree_projected_draws)
  people <- simulated_people(records[[1]])
  n <- 2e5
  onset <- sample(people$onset, n, replace = TRUE, prob = people$w)
  delay_to <- function(to) stats::rlnorm(n, node_mu[[to]], node_sd[[to]])
  admit <- onset + delay_to("admit")
  true <- floor(cbind(
    onset = onset, report = onset + delay_to("report"), admit = admit,
    death = admit + delay_to("death")
  ))
  kept <- true <= node_obs & stats::runif(length(true)) > 0.3
  listed <- rowSums(kept) > 0
  wrong <- kept & stats::runif(length(true)) < 0.1
  true[wrong] <- sample(0:node_obs, sum(wrong), replace = TRUE)
  true[!kept] <- -1
  draws <- suppressWarnings(epidisttree_predicted_draws(fit$fit, fit$data))
  for (e in colnames(true)) {
    got <- as.numeric(draws$.prediction[draws$event == e] - day(0))
    got[is.na(got)] <- -1
    share <- function(x) {
      return(vapply(-1:node_obs, function(d) mean(x == d), numeric(1)))
    }
    expect_lt(max(abs(share(got) - share(true[listed, e]))), 0.025)
  }
})

test_that("date draws use the nodes for open pathways", {
  skip_on_cran()
  withr::local_seed(2)
  records <- list(
    list(onset = NA, report = 6, admit = NA, death = NA, exit = NA),
    list(onset = NA, report = 6, admit = 6, death = NA, exit = NA)
  )
  expect_simulated_dates(node_fit(records, open = TRUE), records, open = TRUE)
})

test_that("date draws use the nodes with an entry event", {
  skip_on_cran()
  withr::local_seed(3)
  # The entry event has happened, though it is not recorded.
  records <- list(list(onset = NA, report = 13, admit = NA, death = NA))
  fit <- node_fit(records, entry = "admit")
  expect_simulated_dates(fit, records, entry = "admit")
})

test_that("date draws use the nodes with Laplace errors", {
  skip_on_cran()
  withr::local_seed(4)
  records <- list(list(onset = NA, report = 6, admit = NA, death = 7))
  fit <- node_fit(records, error = "laplace")
  expect_simulated_dates(fit, records, error = "laplace")
})

test_that("date draws of the latent model use the nodes of its log_lik", {
  skip_on_cran()
  records <- list(list(onset = NA, report = 6, admit = NA, death = 7))
  # The model samples every time, whatever its `quad_nodes`.
  draws <- lapply(2:3, function(nodes) {
    fit <- node_fit(
      records,
      make = as_epidist_tree_latent_model, nodes = nodes
    )
    withr::local_seed(5)
    expect_simulated_dates(fit, records)
    withr::local_seed(5)
    return(suppressWarnings(epidisttree_date_draws(fit$fit, fit$data)))
  })
  expect_identical(draws[[1]], draws[[2]])
  # The marginal model with 5 nodes has the same likelihood.
  marginal <- node_fit(records)
  withr::local_seed(5)
  same <- suppressWarnings(epidisttree_date_draws(marginal$fit, marginal$data))
  expect_equal(draws[[1]]$date, same$date, tolerance = 1e-10)
})
