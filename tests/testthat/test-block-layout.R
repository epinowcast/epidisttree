# Rows per pathway are laid out in equal blocks of whole individuals, so a
# slice of `reduce_sum` cut as the grainsize cuts it never splits one.

# A line list of `n` individuals with distinct onsets, so each is its own
# pattern, with the pathway known for some of them.
block_data <- function(n = 23) {
  ll <- open_linelist()[rep(1:4, length.out = n), ]
  ll$onset <- ll$onset + rep(0:(n %/% 4 + 1), each = 4, length.out = n)
  ll$hosp <- ll$hosp + rep(0:(n %/% 4 + 1), each = 4, length.out = n)
  ll$pathway <- rep(
    list("dead", "alive", c("alive", "dead"), c("alive", "dead")),
    length.out = n
  )
  ll$outcome <- rep(c("died", "lived", NA, NA), length.out = n)
  return(as_epidist_tree_model(
    ll, open_delays(),
    pathway = "pathway", obs_date = as.Date("2025-02-25"),
    max_delay = 12, primary = "uniform"
  ))
}

test_that("rows per pathway are in equal blocks of whole individuals", {
  tdata <- transform_with(block_data(), brms::bf(mu ~ outcome))
  blocks <- attr(tdata, "edt_blocks")
  expect_false(is.null(blocks))
  nb <- blocks[["nb"]]
  size <- blocks[["size"]]
  # A power of two of equal blocks.
  expect_identical(nrow(tdata), as.integer(nb * size))
  expect_identical(bitwAnd(as.integer(nb), as.integer(nb) - 1L), 0L)
  block <- (seq_len(nrow(tdata)) - 1L) %/% size + 1L
  units <- tdata$edt_unit
  # Every individual's rows are in one block.
  for (u in unique(units[units > 0])) {
    expect_length(unique(block[units == u]), 1L)
  }
  # Padding rows hold nothing and are not window rows.
  pad <- units < 0
  expect_true(all(tdata$n[pad] == 0))
  expect_true(all(units %in% c(-1L, 0L, seq_len(max(units)))))
})

test_that("the rows of a stratum stay contiguous within a block", {
  tdata <- transform_with(block_data(), brms::bf(mu ~ outcome))
  size <- attr(tdata, "edt_blocks")[["size"]]
  # Strata are numbered in row order, so a slice holds a run of them.
  expect_false(is.unsorted(tdata$edt_stratum))
  comp <- .edt_components(tdata)
  strata <- .edt_strata(tdata, comp)
  has <- comp$cmp[, 2] > 0
  for (s in seq_len(nrow(strata$range))) {
    rows <- which(tdata$edt_stratum == s & has)
    if (length(rows) == 0) next
    expect_identical(strata$range[s, 1:2], range(rows))
    # A stratum is within one block.
    expect_length(unique((rows - 1L) %/% size), 1L)
  }
  # The first row of a stratum is the one its parameters are read from.
  srow <- .edt_srow(tdata)
  expect_identical(tdata$edt_stratum[srow], seq_along(srow))
  expect_true(all(tdata$n[srow] > 0 | tdata$edt_unit[srow] > 0))
})

test_that("padding adds no components and keeps every individual's", {
  data <- block_data()
  tdata <- transform_with(data, brms::bf(mu ~ outcome))
  comp <- .edt_components(tdata)
  n_g <- length(attr(tdata, "structure")$pathways)
  units <- tdata$edt_unit
  expect_identical(
    sum(comp$cmp[, 2]), as.integer(length(unique(units[units > 0])) * n_g)
  )
  expect_true(all(comp$cmp[units <= 0, 2] == 0))
})

test_that("the root curve's window rows are still found among the padding", {
  data <- block_data()
  tdata <- transform_with(data, brms::bf(mu ~ outcome))
  if (.edt_smooth_curve(tdata)) {
    in_window <- tdata$n == 0 & tdata$edt_unit == 0
    expect_identical(
      sum(in_window), as.integer(attr(tdata, "edt_W")) *
        length(unique(tdata$edt_curve))
    )
  }
  expect_identical(attr(tdata, "edt_blocks")[["nb"]] > 0, TRUE)
})

test_that("fits without rows per pathway have no blocks", {
  tdata <- transform_with(block_data(), brms::bf(mu ~ 1))
  expect_null(attr(tdata, "edt_blocks"))
  expect_true(all(tdata$edt_unit >= 0))
})

test_that("threads of a fit with rows per pathway cut whole blocks", {
  data <- block_data()
  fam <- epidist::epidist_family(data, family = brms::lognormal())
  form <- epidist::epidist_formula(data, fam, brms::bf(mu ~ outcome))
  tdata <- transform_with(data, brms::bf(mu ~ outcome))
  args <- epidist::epidist_fit_args(
    tdata, list(threads = brms::threading(2), init = 0),
    family = fam, formula = form
  )
  expect_s3_class(args$threads, "brmsthreads")
  expect_identical(as.integer(args$threads$threads), 2L)
  expect_identical(
    as.integer(args$threads$grainsize),
    as.integer(attr(tdata, "edt_blocks")[["size"]])
  )
  expect_true(args$threads$static)
  # A number of threads is the same.
  args <- epidist::epidist_fit_args(
    tdata, list(threads = 4, init = 0),
    family = fam, formula = form
  )
  expect_identical(as.integer(args$threads$threads), 4L)
})
