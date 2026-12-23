# A row with a range of days for events below the root reads the messages its
# pattern stores. Its pattern holds the width of each of those ranges.
# The helpers of this file are in helper-ranges.R.

test_that("the widths of later ranges are part of a row's pattern", {
  st <- toy_structure()$st
  D <- 6L
  ev <- match(st$events, range_events())
  row <- c(0L, 4L, 5L, 9L)[ev]
  # The width added to onset, report, hosp and death in turn.
  add <- rbind(
    c(0L, 0L, 0L, 0L), c(0L, 2L, 0L, 0L), c(0L, 2L, 0L, 0L),
    c(0L, 1L, 0L, 0L), c(3L, 2L, 0L, 0L), c(0L, 0L, 2L, 0L),
    c(0L, 0L, 0L, 2L)
  )[, ev]
  n <- nrow(add)
  dates <- matrix(row, n, 4L, byrow = TRUE)
  ix <- .edt_row_index(
    dates, rep(1L, n), rep(Inf, n), st, D, 3L,
    upper = dates + add
  )
  id <- ix$mpat[, 1]
  # The same widths share, whatever the root's, and others do not.
  expect_identical(id[3], id[2])
  expect_identical(id[5], id[2])
  expect_length(unique(id[c(1, 2, 4, 6, 7)]), 5L)
  # A child's table is shared when its own and its leaf's widths agree.
  tables <- ix$kmsg[, c(1, 4)]
  report <- which(apply(tables, 2, function(x) x[2] != x[1]))
  expect_length(report, 1L)
  other <- tables[, 3L - report]
  expect_identical(other[1:5], rep(other[1], 5))
  expect_length(unique(other[c(1, 6, 7)]), 3L)
})

test_that("the key of a range's kernel holds where the window cuts it", {
  key <- function(first, last, tl = NA) {
    off <- .edt_kernel_offsets(first, 0L, 20L, tl, 2L, last)
    return(unname(off[1, ]))
  }
  # A range of one day is a single date.
  expect_identical(key(3L, 3L), unname(
    .edt_kernel_offsets(3L, 0L, 20L, NA, 2L)[1, ]
  ))
  # Each end is measured from the end of the window it can cross.
  expect_identical(key(1L, 9L)[1:2], c(1L, 4L))
  expect_identical(key(9L, 18L)[1:2], c(4L, 1L))
  # Ranges with a different part inside the window differ, and those wholly
  # outside it do not.
  expect_false(identical(key(-3L, 3L), key(-5L, 1L)))
  expect_false(identical(key(17L, 23L), key(15L, 21L)))
  expect_identical(key(-12L, -6L), key(-15L, -9L))
  expect_false(identical(key(4L, 10L, 9L), key(4L, 10L, 8L)))
  # A kernel reaches back from the first day, 4, to an observation time two
  # days before it and no further.
  expect_false(identical(key(4L, 10L, 2L), key(4L, 10L, 1L)))
  expect_identical(key(4L, 10L, 1L), key(4L, 10L, 0L))
})

test_that("a row with a later range uses its pattern's stored messages", {
  skip_if_no_cmdstan()
  ll <- later_range_linelist()
  recorded <- rowSums(!is.na(ll[c("report", "hosp", "death")])) > 0
  data <- range_model(ll[recorded & later_ranged(ll), ])
  fns <- compile_edt_functions(data)
  args <- edt_lpmf_args(data, range_dpars(data))
  expect_true(is.finite(do.call(fns$tree_lpmf, args)))
  # A store with no room is refused only by a row that uses it.
  args$cix <- lapply(args$cix, function(x) {
    x[3] <- x[2]
    return(x)
  })
  expect_error(do.call(fns$tree_lpmf, args), "too little room")
})

test_that("rows with later ranges match R and their own messages", {
  skip_if_no_cmdstan()
  ll <- later_range_linelist()
  for (primary in c("uniform", "expgrowth", "curve")) {
    for (obs in list(as.Date("2025-02-08"), as.Date("2025-04-15"), Inf)) {
      expect_ranges_match(ll, obs, primary)
    }
  }
})

test_that("rows with later ranges and kernel errors match R", {
  skip_if_no_cmdstan()
  ll <- later_range_linelist()
  for (error in list("laplace", c("uniform", "normal"))) {
    for (primary in c("uniform", "curve")) {
      for (obs in list(as.Date("2025-02-08"), as.Date("2025-05-20"), Inf)) {
        expect_ranges_match(ll, obs, primary, error)
      }
    }
  }
})

test_that("later ranges across the window's ends and each other match R", {
  skip_if_no_cmdstan()
  D <- 6L
  st <- toy_structure()$st
  fns <- toy_fns(D)
  ev <- match(st$events, range_events())
  # First and last days of onset, report, hosp and death. The ranges of hosp
  # and of death below it are apart, overlap, are the same week, hold one
  # another or are in the wrong order. Others end on the observation day,
  # 20, or start before the window does, on day -8.
  rows <- list(
    list(c(0L, 2L, 3L, 9L), c(0L, 2L, 5L, 12L)),
    list(c(0L, 2L, 3L, 5L), c(0L, 2L, 9L, 11L)),
    list(c(0L, 2L, 3L, 3L), c(0L, 2L, 9L, 9L)),
    list(c(0L, 2L, 3L, 4L), c(0L, 2L, 12L, 6L)),
    list(c(0L, 2L, 5L, 3L), c(0L, 2L, 6L, 12L)),
    list(c(0L, 2L, 9L, 1L), c(0L, 2L, 12L, 4L)),
    list(c(0L, 1L, 3L, NA), c(0L, 7L, 9L, NA)),
    list(c(0L, NA, NA, 4L), c(0L, NA, NA, 10L)),
    list(c(NA, 1L, 3L, 5L), c(NA, 4L, 9L, 6L)),
    list(c(0L, 14L, 14L, 17L), c(6L, 20L, 20L, 20L)),
    list(c(-6L, -10L, -9L, -5L), c(-6L, -4L, -3L, -3L)),
    list(c(-6L, -12L, -4L, -11L), c(-6L, -9L, -4L, -3L))
  )
  for (growth in c(FALSE, TRUE)) {
    for (error in list("uniform", c("uniform", "laplace"))) {
      pars <- range_pars(D, growth, error)
      for (tobs in c(20, Inf)) {
        win <- if (tobs == 20) 29L else 40L
        for (x in rows) {
          dates <- x[[1]][ev]
          upper <- x[[2]][ev]
          want <- .edt_upward(
            dates, 1L, tobs, -8L, win, pars, st, D,
            upper = upper
          )
          for (fast in c(FALSE, TRUE)) {
            got <- stan_closed(
              fns, dates, 1L, tobs, -8L, win, pars, st, D,
              fast = fast, upper = upper
            )
            expect_equal(got, want$loglik + want$lnorm,
              tolerance = 1e-9,
              label = paste(
                toString(error), growth, tobs, toString(x), fast
              )
            )
          }
        }
      }
    }
  }
})

test_that("ranges in rows with an unknown pathway match R", {
  skip_if_no_cmdstan()
  ll <- open_linelist()
  ll <- ll[rep(seq_len(nrow(ll)), 2), ]
  ll$pathway <- list(c("alive", "dead"))
  ll$hosp_upr <- ll$hosp + rep_len(c(3L, 0L, 6L), nrow(ll))
  ll$death_upr <- ll$death + 2L
  ll$discharge_upr <- ll$discharge + 4L
  data <- suppressMessages(as_epidist_tree_model(
    ll, with_families(open_delays()),
    pathway = "pathway", obs_date = as.Date("2025-01-25"), max_delay = 21,
    primary = "uniform", quad_nodes = 1L
  ))
  dp <- lapply(open_dpars(data, 1, 0.3), identity)
  dp <- dp[setdiff(names(dp), names(.edt_fixed(data)))]
  fns <- compile_edt_functions(data)
  prep <- mock_prep(data, dp)
  expected <- sum(vapply(
    seq_len(nrow(data)), .edt_log_lik, numeric(1),
    prep = prep
  ))
  got <- do.call(fns$tree_lpmf, edt_lpmf_args(data, dp))
  expect_equal(got, expected, tolerance = 1e-8)
})
