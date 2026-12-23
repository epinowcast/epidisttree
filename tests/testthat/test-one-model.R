# One observation model: every row has an observation time, `Inf` for none.

test_that("the observation time defaults to the latest recorded date", {
  toy <- toy_structure()
  ll <- toy_linelist()
  latest <- max(unlist(lapply(ll, as.Date)), na.rm = TRUE)
  data <- as_epidist_tree_model(ll, toy$delays, max_delay = 6L)
  given <- as_epidist_tree_model(
    ll, toy$delays,
    max_delay = 6L, obs_date = as.Date(latest)
  )
  expect_identical(
    as.numeric(attr(data, "obs_date")), as.numeric(as.Date(latest))
  )
  expect_identical(data$edt_tobs, given$edt_tobs)
  expect_true("pmissonset" %in% .edt_dpar_spec(data)$dpars)
  # One observation time gives every row the same range of wrong dates,
  # from date_min to that time.
  n_err <- as.integer(latest - as.integer(attr(data, "date_min"))) + 1L
  expect_true(all(data$edt_win == n_err))
})

test_that("obs_date = Inf turns censoring off but keeps the error range", {
  toy <- toy_structure()
  ll <- toy_linelist()
  data <- as_epidist_tree_model(ll, toy$delays, max_delay = 6L)
  inf <- as_epidist_tree_model(
    ll, toy$delays,
    max_delay = 6L, obs_date = Inf
  )
  expect_true(all(.edt_is_inf(inf$edt_tobs)))
  # Wrong dates keep their range. The root window can end earlier.
  expect_identical(inf$edt_ewin, data$edt_win)
  expect_true(all(inf$edt_win <= inf$edt_ewin))
  expect_identical(inf$edt_tref, data$edt_tref)
  expect_identical(attr(inf, "obs_date"), attr(data, "obs_date"))
  # Per row: a column with `Inf` for some rows.
  ll$obs <- as.Date(c("2025-01-09", "2025-01-12", NA))
  ll$obs[3] <- as.Date(Inf)
  mixed <- as_epidist_tree_model(
    ll, toy$delays,
    max_delay = 6L, obs_date = "obs"
  )
  expect_identical(.edt_is_inf(mixed$edt_tobs), c(FALSE, FALSE, TRUE))
  # The window ends at the latest finite observation time, and each
  # censored row's range of wrong dates ends at its own.
  expect_identical(
    as.numeric(attr(mixed, "obs_date")), as.numeric(as.Date("2025-01-12"))
  )
  expect_identical(diff(mixed$edt_win[1:2]), 3L)
  expect_identical(mixed$edt_ewin[3], mixed$edt_win[2])
  expect_identical(mixed$edt_ewin[1:2], mixed$edt_win[1:2])
})

test_that("rows whose events have all occurred are flagged", {
  toy <- toy_structure()
  st <- toy$st
  D <- 4L
  reach <- max(st$depth) * (D - 1L)
  dates <- rbind(c(0L, 2L, NA, NA), c(0L, 2L, NA, NA), c(0L, 2L, 1L, NA))
  dates <- dates[, match(st$events, c("onset", "report", "hosp", "death"))]
  tobs <- c(2L + reach, 1L + reach, .edt_inf_time)
  all_occurred_key <- .edt_all_occurred_key(dates, rep(1L, 3), tobs, st, D)
  expect_gt(all_occurred_key[1], 0L)
  expect_identical(all_occurred_key[2], 0L)
  expect_gt(all_occurred_key[3], 0L)
  # Rows with the same pathway and recorded events share a key.
  expect_identical(all_occurred_key[1], .edt_all_occurred_key(
    dates[2, , drop = FALSE], 1L,
    .edt_inf_time, st, D
  ))
  expect_false(all_occurred_key[3] == all_occurred_key[1])
})

test_that("all-wrong roots are looked up for all-occurred and split rows", {
  st <- toy_structure()$st
  D <- 4L
  reach <- max(st$depth) * (D - 1L)
  m <- .edt_missing_date
  dates <- rbind(
    c(0L, 2L, m, m), c(0L, 2L, m, m), c(0L, 2L, m, m), c(0L, 2L, 1L, m)
  )
  dates <- dates[, match(st$events, c("onset", "report", "hosp", "death"))]
  tobs <- c(2L + reach, 3L, 3L, .edt_inf_time)
  ix <- row_index(
    dates, rep(1L, 4), tobs, st, D, 3L,
    split = c(FALSE, TRUE, FALSE, TRUE)
  )
  key <- .edt_row_pattern(dates, rep(1L, 4), st)
  expect_identical(ix$all_occurred_key > 0L, c(TRUE, FALSE, FALSE, TRUE))
  # A row with a finite observation time whose events have all occurred and a
  # pending row that is split look up their all-wrong roots. A row without
  # censoring has none.
  expect_identical(ix$all_wrong_key, c(key[1:2], 0L, 0L))
})

test_that("a row with an observation time looks up its all-wrong roots", {
  toy <- toy_structure()
  ll <- toy_linelist()
  all_wrong <- function(...) {
    edt_data <- as_epidist_tree_model(
      ll, toy$delays,
      max_delay = 6L, ...
    )
    ix <- .edt_data_index(edt_data)
    expect_true(any(ix$all_occurred_key == 0L))
    expect_length(ix$all_wrong_key, nrow(edt_data))
    return(ix$all_wrong_key > 0L)
  }
  # The split does not depend on the root prior or its window.
  expect_true(all(all_wrong()))
  expect_true(all(all_wrong(primary = "uniform")))
  expect_true(all(
    all_wrong(primary = "uniform", date_min = as.Date("2025-01-01"))
  ))
})
