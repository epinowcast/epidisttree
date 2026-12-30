# Helpers shared by the test-shared-messages-* files.

# Rows that differ only in where they fall in calendar time share their
# messages below the root. These tests check that sharing them leaves the
# likelihood unchanged.

# Toy line list rows with the same dates relative to their earliest, placed
# at several calendar positions and some repeated, in onset, report, hosp
# and death order.
# The data with `pmiss` a parameter rather than fixed. Data with no row
# censored fixes it, which compiles a different model. Leaving it free
# gives every observation time of a model the same Stan code, so the tests
# compile it once.
free_pmiss <- function(data) {
  fixed <- .edt_fixed(data)
  fixed$pmiss <- NULL
  attr(data, "edt_fixed") <- fixed
  return(data)
}

shifted_linelist <- function(events, base, shifts = c(0, 0, 3, 7, 12)) {
  day0 <- as.Date("2025-01-01")
  out <- do.call(rbind, lapply(shifts, function(s) {
    m <- do.call(rbind, base) + s
    d <- as.data.frame(lapply(seq_len(ncol(m)), function(e) day0 + m[, e]))
    names(d) <- events
    return(d)
  }))
  rownames(out) <- NULL
  return(out)
}

toy_shift_base <- function() {
  return(list(
    c(0, 2, 3, 6), c(0, 2, NA, 5), c(NA, 1, 0, 4), c(0, 1, 2, NA),
    c(NA, 0, NA, NA), c(0, 9, 1, 2), c(1, 2, 3, 6), c(0, NA, NA, NA)
  ))
}

# A tree of depth three, which the closed form does not cover.
deep_delays <- function() {
  return(with_families(epidisttree_delays(
    from = c("onset", "onset", "hosp", "icu"),
    to = c("report", "hosp", "icu", "death"),
    name = c("a", "oh", "hi", "id")
  )))
}

deep_shift_base <- function() {
  return(list(
    c(0, 2, 3, 5, 9), c(0, 1, NA, NA, 7), c(NA, 2, 0, 1, NA),
    c(0, 12, 1, 3, NA), c(NA, NA, NA, 0, 4),
    # Rows that differ from the first only in the root's date, including a
    # root long before every other record and one after them all, and a
    # row with only its root recorded.
    c(1, 2, 3, 5, 9), c(NA, 2, 3, 5, 9), c(-30, 0, 1, 3, 7),
    c(12, 0, 1, 2, 5), c(0, NA, NA, NA, NA)
  ))
}

deep_dpars <- function(data) {
  dps <- unlist(.edt_delay_dpars(attr(data, "delays")))
  out <- as.list(ifelse(startsWith(dps, "mu"), 1, 0.6))
  names(out) <- dps
  return(c(out, list(perror = 0.1, pmiss = 0.2)))
}

# The lpmf of `args` summed over row slices, as `reduce_sum` calls it.
# `dpars` names the parameters, which are by row.
sliced_lpmf <- function(fns, args, dpars, slices) {
  n_e <- sum(grepl("^d[0-9]+$", names(args)))
  by_rows <- c(
    "y", "g", "tobs", "tcens", "tref", "win", "ewin",
    paste0("d", seq_len(n_e)), "stratum", "w", dpars
  )
  return(sum(vapply(slices, function(i) {
    sl <- args
    sl[by_rows] <- lapply(args[by_rows], `[`, i)
    sl$start <- min(i)
    return(do.call(fns$tree_lpmf, sl))
  }, numeric(1))))
}

# The Stan lpmf of `data` with shared messages, with every row building its
# own, and the R likelihood summed over rows.
shared_lpmfs <- function(data, dp, fns, lq = NULL) {
  # Parameters the data fixes, such as pmiss without censoring, take their
  # fixed value.
  dp <- dp[setdiff(names(dp), names(.edt_fixed(data)))]
  prep_data <- data
  dpars <- dp
  if (!is.null(lq)) {
    attr(prep_data, "root_lq") <- lq
    dpars <- c(dp, lroot = 0)
  }
  prep <- mock_prep(prep_data, dp)
  expected <- sum(vapply(
    seq_len(nrow(data)), .edt_log_lik, numeric(1),
    prep = prep
  ))
  lpmf_args <- edt_lpmf_args(data, dpars)
  if (!is.null(lq)) lpmf_args$lq <- matrix(lq, ncol = 1L)
  alone <- lpmf_args
  # No row shares its messages: every pattern is 0.
  alone$cix <- lapply(alone$cix, function(x) {
    x[1:3] <- 0L
    return(x)
  })
  n <- nrow(data)
  return(c(
    shared = do.call(fns$tree_lpmf, lpmf_args),
    alone = do.call(fns$tree_lpmf, alone),
    sliced = sliced_lpmf(
      fns, lpmf_args, names(dpars), list(seq_len(n %/% 3), (n %/% 3 + 1):n)
    ),
    expected = expected
  ))
}

# Rows whose children of the root match in some patterns and differ in
# others, in onset, report, hosp and death order. The first two differ only
# in the report, the first and third only in the days from hosp to death.
tabled_base <- function() {
  return(list(
    c(0, 2, 3, 6), c(0, 4, 3, 6), c(0, 2, 3, 7), c(0, 2, 3, NA),
    c(0, 7, 3, NA), c(0, 2, NA, 6), c(0, NA, NA, 6), c(0, 2, NA, NA),
    c(NA, 2, 3, 6), c(NA, 5, 4, 6), c(0, NA, 3, 6), c(NA, NA, NA, 6)
  ))
}

# Checks that shared grid tables match unshared ones on random rows and shifts,
# for wrong dates of the family `error`.
expect_shared_random <- function(error) {
  delays <- deep_delays()
  ev <- c("onset", "report", "hosp", "icu", "death")
  withr::local_seed(401)
  # Random rows: a root anywhere before, among or after the other records,
  # events dropped at random, each placed at several calendar days.
  base <- lapply(seq_len(14), function(i) {
    root <- sample(-35:14, 1)
    x <- c(root, root + sample(0:12, 4, replace = TRUE))
    x[sample.int(5, sample(0:3, 1))] <- NA
    return(x)
  })
  ll <- shifted_linelist(ev, base, shifts = sample(0:40, 4))
  for (primary in c("expgrowth", "curve")) {
    for (obs in list(as.Date("2025-01-20"), as.Date("2025-02-15"), Inf)) {
      # A cut drops the records after the observation date.
      kept <- ll
      if (is.finite(obs)) {
        kept[] <- lapply(kept, function(x) replace(x, !is.na(x) & x > obs, NA))
        expect_gt(sum(is.na(kept)), sum(is.na(ll)))
        kept <- kept[rowSums(!is.na(kept)) > 0, ]
      }
      model <- suppressMessages(as_epidist_tree_model(
        kept, delays,
        obs_date = obs, max_delay = 8L, primary = primary, quad_nodes = 1L
      ))
      model <- free_pmiss(model)
      attr(model, "error") <- error
      attr(model, "error_reach") <- .edt_error_reach(error)
      fns <- compile_edt_functions(model)
      dp <- deep_dpars(model)
      dp$perror <- 0.3
      spec <- .edt_dpar_spec(model)
      extra <- list(errorscale = 2, errorsd = 1.5, errorthetanormal = 0.4)
      dp <- c(dp, extra[intersect(names(extra), spec$dpars)])
      if (primary == "expgrowth") dp$pgrowth <- -0.03
      lq <- NULL
      if (primary == "curve") {
        lq <- as.vector(toy_lroot(attr(model, "edt_W"), n = 1))
      }
      out <- shared_lpmfs(model, dp, fns, lq)
      label <- paste(primary, toString(error), format(obs))
      expect_equal(out[["shared"]], out[["expected"]],
        tolerance = 1e-8, label = label
      )
      expect_equal(out[["shared"]], out[["alone"]],
        tolerance = 1e-12, label = label
      )
    }
  }
  return(invisible(NULL))
}
