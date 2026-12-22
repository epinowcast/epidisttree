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
  kids <- .edt_kids(st)
  # Events are onset, hosp, report and death. Report and hosp are children
  # of onset, and death is below hosp.
  expect_identical(kids$kids, matrix(c(3L, 2L, 0L, 0L), 1))
  expect_identical(kids$below, matrix(c(0L, 4L, 0L, 0L), 1))
})

test_that("each row's closed-form indices are built once in R", {
  st <- toy_structure()$st
  m <- .edt_missing_date
  dates <- rbind(c(0L, m, 2L, 5L), c(0L, 1L, m, m))
  rt <- .edt_row_index(dates, c(1L, 1L), c(8L, 30L), st, 4L, 3L)
  # The second row is far from its observation time.
  expect_identical(rt$far == 0L, c(TRUE, FALSE))
  # Each event's column of evidence coefficients, by whether it is recorded.
  expect_identical(rt$cfcol[1, ], c(5L, 2L, 7L, 8L))
  # The earliest and the latest record.
  expect_identical(rt$root[1, ], c(0L, 5L))
  # Basis functions and offsets of the terms of each child's message.
  expect_identical(rt$basis[1, 1, ], c(1L, 4L, 0L, -1L, -1L))
  expect_identical(rt$offset[1, 1, ], c(2L, 8L, 0L, 0L, 0L))
  expect_identical(rt$basis[1, 2, ], c(-1L, 7L, 8L, 5L, 0L))
  expect_identical(rt$offset[1, 2, ], c(0L, 5L, 8L, 8L, 0L))
  retro <- rt
  expect_identical(retro$cfcol[2, ], c(5L, 6L, 3L, 4L))
  expect_identical(retro$root[2, ], c(0L, 1L))
  expect_identical(retro$basis[2, 1, ], c(-1L, -1L, 0L, -1L, -1L))
  expect_identical(retro$offset[2, 1, ], rep(0L, 5))
  expect_identical(retro$basis[2, 2, ], c(2L, -1L, -1L, -1L, 0L))
  expect_identical(retro$offset[2, 2, ], c(1L, 0L, 0L, 0L, 0L))
})

test_that(".edt_pack_kids() puts kids then below for each pathway", {
  delays <- epidisttree_delays(
    from = c("onset", "onset", "hosp"), to = c("report", "hosp", "death"),
    name = c("a", "b", "c")
  )
  kids <- .edt_kids(.edt_delay_structure(delays))
  out <- .edt_pack_kids(kids)
  expect_identical(dim(out), c(nrow(kids$kids), 2L, ncol(kids$kids)))
  for (g in seq_len(nrow(kids$kids))) {
    expect_identical(out[g, 1, ], kids$kids[g, ])
    expect_identical(out[g, 2, ], kids$below[g, ])
  }
})
