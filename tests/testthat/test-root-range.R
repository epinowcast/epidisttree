# A row whose only recorded range of days is the root's reads the messages
# its pattern stores, as a row with a single root date does.
# The helpers of this file are in helper-ranges.R.

test_that("the root's last day does not enter a row's pattern", {
  st <- toy_structure()$st
  D <- 6L
  dates <- rbind(c(0L, 4L, 5L, 9L), c(0L, 4L, 5L, 9L), c(0L, 4L, 5L, 9L))
  dates <- dates[, match(st$events, range_events())]
  root <- st$order[1, 1]
  upper <- dates
  upper[2, root] <- 2L
  upper[3, root] <- 12L
  index <- function(tobs) {
    return(row_index(
      dates, rep(1L, 3), rep(tobs, 3), st, D, 3L,
      upper = upper
    ))
  }
  all_occurred <- index(Inf)
  expect_identical(all_occurred$mpat[2, ], all_occurred$mpat[1, ])
  expect_identical(all_occurred$mpat[3, ], all_occurred$mpat[1, ])
  # Near the observation time the roots are summed up to the latest day
  # recorded, so a range that ends after every other record moves the cut.
  pending <- index(13)
  expect_identical(pending$all_occurred, rep(0L, 3))
  expect_identical(pending$mpat[2, ], pending$mpat[1, ])
  expect_false(pending$mpat[3, 1] == pending$mpat[1, 1])
  expect_identical(pending$root[, 2], c(9L, 9L, 12L))
  # A range's last day decides whether a row's events have all occurred.
  reach <- .edt_reach(st, D)[1]
  expect_identical(index(9 + reach)$all_occurred > 0L, c(TRUE, TRUE, FALSE))
})

test_that("a row with only its root known to a range uses stored messages", {
  skip_if_no_cmdstan()
  # Every row has a range for its root, and nothing else has one.
  ll <- root_range_linelist()
  ll <- ll[!is.na(ll$onset) & ll$onset_upr > ll$onset, ]
  data <- range_model(ll)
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

test_that("rows with a range for the root match R and their own messages", {
  skip_if_no_cmdstan()
  ll <- root_range_linelist()
  for (primary in c("uniform", "expgrowth", "curve")) {
    for (obs in list(as.Date("2025-02-08"), as.Date("2025-04-15"), Inf)) {
      expect_ranges_match(ll, obs, primary)
    }
  }
})

test_that("rows with a range for the root and kernel errors match R", {
  skip_if_no_cmdstan()
  ll <- root_range_linelist()
  for (error in list("laplace", c("uniform", "normal"))) {
    for (obs in list(as.Date("2025-02-08"), as.Date("2025-05-20"), Inf)) {
      expect_ranges_match(ll, obs, error = error)
    }
  }
})

test_that("a range for the root across a cut or the window's ends matches R", {
  skip_if_no_cmdstan()
  D <- 6L
  st <- toy_structure()$st
  fns <- toy_fns(D)
  root <- st$order[1, 1]
  # The window holds days -40 to 30 or to the observation time, 20. A range
  # starts before it, ends after it, spans every record or misses them all.
  ranges <- list(
    c(-45L, -38L), c(-50L, -42L), c(-30L, -24L), c(-2L, 1L), c(0L, 0L),
    c(1L, 12L), c(9L, 20L), c(-45L, 20L)
  )
  below <- list(c(NA, 2L, 3L, 6L), c(NA, 2L, NA, NA), c(NA, NA, NA, NA))
  for (growth in c(FALSE, TRUE)) {
    for (error in list("uniform", c("uniform", "laplace"))) {
      pars <- range_pars(D, growth, error)
      for (tobs in c(20, Inf)) {
        win <- if (tobs == 20) 61L else 71L
        for (x in below) {
          for (range in ranges) {
            dates <- x[match(st$events, range_events())]
            dates[root] <- range[1]
            upper <- dates
            upper[root] <- range[2]
            want <- upward_of(
              dates, 1L, tobs, -40L, win, pars, st, D,
              upper = upper
            )
            for (fast in c(FALSE, TRUE)) {
              got <- stan_closed(
                fns, dates, 1L, tobs, -40L, win, pars, st, D,
                fast = fast, upper = upper
              )
              expect_equal(got, want$loglik + want$lnorm,
                tolerance = 1e-9,
                label = paste(
                  toString(error), growth, tobs, toString(x),
                  toString(range), fast
                )
              )
            }
          }
        }
      }
    }
  }
})
