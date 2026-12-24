test_that("the closed form applies to depth two trees with path nodes", {
  expect_true(.edt_closed_ok(1L, toy_structure()$st))
  branching <- epidisttree_delays(
    from = c("onset", "hosp", "hosp"), to = c("hosp", "death", "report")
  )
  expect_false(.edt_closed_ok(1L, .edt_delay_structure(branching)))
  deep <- epidisttree_delays(
    from = c("onset", "hosp", "icu"), to = c("hosp", "icu", "death")
  )
  expect_false(.edt_closed_ok(1L, .edt_delay_structure(deep)))
})

test_that("the children of each root are indexed once per pathway", {
  st <- toy_structure()$st
  below_root <- .edt_root_children(st)
  # Events are onset, hosp, report and death. Report and hosp are children
  # of onset, and death is below hosp.
  expect_identical(below_root$root_children, matrix(c(3L, 2L, 0L, 0L), 1))
  expect_identical(below_root$below, matrix(c(0L, 4L, 0L, 0L), 1))
})

test_that("each row's closed-form indices are built once in R", {
  st <- toy_structure()$st
  m <- .edt_missing_date
  dates <- rbind(c(0L, m, 2L, 5L), c(0L, 1L, m, m))
  rt <- row_index(dates, c(1L, 1L), c(8L, 30L), st, 4L, 3L)
  # The second row's events have all occurred.
  expect_identical(rt$all_occurred_key == 0L, c(TRUE, FALSE))
  # Each event's column of evidence coefficients, by whether it is recorded.
  expect_identical(rt$cfcol[1, ], c(5L, 2L, 7L, 8L))
  # The earliest and the latest record.
  expect_identical(rt$root[1, ], c(0L, 5L))
  # Basis functions and offsets of the terms of each child's message.
  expect_identical(rt$basis[1, 1, ], c(1L, 4L, 0L, -1L, -1L))
  expect_identical(rt$offset[1, 1, ], c(2L, 8L, 0L, 0L, 0L))
  expect_identical(rt$basis[1, 2, ], c(-1L, 7L, 8L, 5L, 0L))
  expect_identical(rt$offset[1, 2, ], c(0L, 5L, 8L, 8L, 0L))
  expect_identical(rt$cfcol[2, ], c(5L, 6L, 3L, 4L))
  expect_identical(rt$root[2, ], c(0L, 1L))
  expect_identical(rt$basis[2, 1, ], c(-1L, -1L, 0L, -1L, -1L))
  expect_identical(rt$offset[2, 1, ], rep(0L, 5))
  expect_identical(rt$basis[2, 2, ], c(2L, -1L, -1L, -1L, 0L))
  expect_identical(rt$offset[2, 2, ], c(1L, 0L, 0L, 0L, 0L))
})

test_that(".edt_pack_root_children() puts root children before those below", {
  delays <- epidisttree_delays(
    from = c("onset", "onset", "hosp"), to = c("report", "hosp", "death"),
    name = c("a", "b", "c")
  )
  below_root <- .edt_root_children(.edt_delay_structure(delays))
  out <- .edt_pack_root_children(below_root)
  expect_identical(
    dim(out),
    c(nrow(below_root$root_children), 2L, ncol(below_root$root_children))
  )
  for (g in seq_len(nrow(below_root$root_children))) {
    expect_identical(out[g, 1, ], below_root$root_children[g, ])
    expect_identical(out[g, 2, ], below_root$below[g, ])
  }
})

test_that("rows with and without all-wrong keys match log_lik in any slice", {
  skip_if_no_cmdstan()
  toy <- toy_structure()
  ll <- toy_linelist()
  ll <- ll[c(1, 2, 3, 1, 2, 3), ]
  ll$obs <- as.Date(rep(c("2025-01-10", NA), each = 3))
  ll$obs[4:6] <- Inf
  data <- suppressMessages(as_epidist_tree_model(
    ll, toy$delays,
    max_delay = 6L, quad_nodes = 1L, obs_date = "obs", primary = "uniform"
  ))
  fns <- compile_edt_functions(data)
  dp <- toy_dpars(n = 1)
  dp$perror <- 0.3
  # The `all_wrong_key` of each row's component.
  all_wrong_key <- vapply(edt_lpmf_args(data, dp)$crow, `[`, numeric(1), 5)
  inf <- .edt_is_inf(data$edt_tobs)
  expect_true(any(all_wrong_key[!inf] > 0))
  expect_true(all(all_wrong_key[inf] == 0))
  # A fit splits rows with different windows into strata.
  both <- data
  both$edt_stratum <- 1L + inf
  attr(both, "edt_srow") <- match(1:2, both$edt_stratum)
  attr(both, "edt_spmf") <- matrix(1L, 2, nrow(attr(data, "delays")))
  parts <- list(both = both, all_occurred = data[inf, ], pending = data[!inf, ])
  for (name in names(parts)) {
    part <- parts[[name]]
    prep <- mock_prep(part, dp)
    r <- vapply(
      seq_len(nrow(part)), prep$family$log_lik, numeric(1),
      prep = prep
    )
    lp <- do.call(fns$tree_lpmf, edt_lpmf_args(part, dp))
    expect_equal(lp, sum(part$n * r), tolerance = 1e-8, label = name)
  }
})

test_that("events still pending are possible on the grid when pmiss is 0", {
  skip_if_no_cmdstan()
  day <- as.Date("2025-01-10")
  mu <- log(4)
  sigma <- 0.5
  # The first `recorded` events of a chain of `events`, 3 days apart, for two
  # people whose last record is 10 and 4 days before the observation time.
  chain_ll <- function(events, recorded) {
    name <- letters[seq_len(events)]
    linelist <- as.data.frame(lapply(seq_len(events), function(e) {
      last <- if (e <= recorded) c(30, 36) else c(NA, NA)
      return(day + last - 3 * (recorded - e))
    }), col.names = name)
    dat <- suppressMessages(as_epidist_tree_model(
      linelist,
      with_families(
        epidisttree_delays(name[-events], name[-1]),
        epidisttree_family("lognormal")
      ),
      obs_date = day + 40, date_min = day, max_delay = 30, primary = "uniform",
      quad_nodes = 1
    ))
    dpars <- .edt_dpar_spec(dat)$dpars
    pars <- list(perror = 0, pmiss = 0)
    pars[grep("^mu", dpars, value = TRUE)] <- mu
    pars[grep("^sigma", dpars, value = TRUE)] <- sigma
    fns <- compile_edt_functions(dat)
    return(do.call(fns$tree_lpmf, edt_lpmf_args(dat, pars)))
  }
  # Only the first pending event adds to the density, so a longer chain has
  # that of the one that ends there, which has a closed form.
  for (recorded in 2:3) {
    short <- chain_ll(recorded + 1, recorded)
    expect_true(is.finite(short))
    expect_equal(chain_ll(5, recorded), short, tolerance = 1e-10)
  }
})
