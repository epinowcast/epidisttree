# The latent likelihood of a row does not depend on where the days are
# counted from. Every day of a row is relative to the start of its root
# window, `tref`, so a row with a window that starts well before its first
# date has the same density as that row with every day moved to count from
# the start of the window. The row has an entry event, a last contact day and
# a range of days.

latent_tref_data <- function() {
  delays <- with_families(
    epidisttree_delays(
      c("onset", "onset"), c("report", "hosp"),
      name = c("a", "oh")
    ),
    epidisttree_family("lognormal", oh = "gamma")
  )
  d0 <- as.Date("2025-01-10")
  rows <- data.frame(
    onset = d0, report = d0 + 3, hosp = as.Date(NA), onset_upr = d0 + 1,
    contact = d0 + 6
  )
  out <- suppressWarnings(suppressMessages(as_epidist_tree_latent_model(
    rows, delays,
    obs_date = d0 + 12, date_min = d0 - 10, max_delay = 12,
    primary = "uniform", entry = "report", last_contact = "contact"
  )))
  return(out)
}

# The latent lpmf of every row of `data`, with its times fixed.
latent_lpmf <- function(fns, data, pars, u = 0.4, w = 0.6, reach = 0L,
                        uppers = .edt_model_dates(data, "edt_u")) {
  st <- attr(data, "structure")
  n_e <- length(st$events)
  days <- lapply(seq_len(n_e), function(e) {
    return(as.integer(data[[paste0("edt_d", e)]]))
  })
  names(days) <- paste0("d", seq_len(n_e))
  call_args <- c(
    list(
      y = data$y, g = data$edt_pathway, tobs = data$edt_tobs,
      tcens = data$edt_tcens, tref = data$edt_tref, win = data$edt_win,
      ewin = data$edt_ewin
    ),
    days,
    list(
      curve = data$edt_curve, w = data$n, paths = data$edt_paths,
      tree = Map(
        list, rows(st$active), rows(st$parent), rows(st$pdelay),
        rows(st$order)
      ),
      Dk = as.array(unname(attr(data, "max_delay"))), start = 1L,
      error_reach = reach,
      entry = .edt_entry_index(attr(data, "entry"), st),
      uppers = rows(uppers), primary_params = numeric(0),
      u = matrix(u, nrow(data), n_e), wt = matrix(w, nrow(data), n_e)
    ),
    lapply(pars, rep_len, length.out = nrow(data))
  )
  return(do.call(fns$tree_lpmf, call_args))
}

test_that("the latent likelihood does not depend on the root window start", {
  skip_if_no_cmdstan()
  data <- latent_tref_data()
  expect_lt(data$edt_tref, -5L)
  expect_lt(data$edt_tcens, data$edt_tobs)
  dp <- list(
    mu = 0.3, sigma = 0.5, muoh = 1, shapeoh = 2, perror = 0.1, pmiss = 0.2
  )
  pars <- stan_dpars(data, dp)
  fns <- compile_edt_functions(data)
  here <- latent_lpmf(fns, data, pars)
  moved <- data
  shift <- data$edt_tref
  for (e in seq_along(attr(data, "structure")$events)) {
    col <- paste0("edt_d", e)
    moved[[col]] <- ifelse(
      data[[col]] == .edt_missing_date, data[[col]], data[[col]] - shift
    )
  }
  moved$edt_tobs <- data$edt_tobs - shift
  moved$edt_tcens <- data$edt_tcens - shift
  moved$edt_tref <- 0L
  uppers <- .edt_model_dates(data, "edt_u")
  expect_gt(max(uppers[, 1] - data$edt_d1), 0L)
  uppers <- ifelse(uppers == .edt_missing_date, uppers, uppers - shift)
  expect_true(is.finite(here))
  expect_equal(
    latent_lpmf(fns, moved, pars, uppers = uppers), here,
    tolerance = 1e-10
  )
})

test_that("the latent likelihood with kernels does not depend on the window start", {
  skip_if_no_cmdstan()
  data <- latent_with_error(latent_tref_data(), "laplace", 12L)
  expect_lt(data$edt_tref, -5L)
  expect_lt(data$edt_tcens, data$edt_tobs)
  dp <- list(
    mu = 0.3, sigma = 0.5, muoh = 1, shapeoh = 2, perror = 0.1, pmiss = 0.2,
    errorscale = 3
  )
  pars <- stan_dpars(data, dp)
  fns <- compile_edt_functions(data)
  here <- latent_lpmf(fns, data, pars, reach = 12L)
  moved <- data
  shift <- data$edt_tref
  for (e in seq_along(attr(data, "structure")$events)) {
    col <- paste0("edt_d", e)
    moved[[col]] <- ifelse(
      data[[col]] == .edt_missing_date, data[[col]], data[[col]] - shift
    )
  }
  moved$edt_tobs <- data$edt_tobs - shift
  moved$edt_tcens <- data$edt_tcens - shift
  moved$edt_tref <- 0L
  uppers <- .edt_model_dates(data, "edt_u")
  expect_gt(max(uppers[, 1] - data$edt_d1), 0L)
  uppers <- ifelse(uppers == .edt_missing_date, uppers, uppers - shift)
  expect_true(is.finite(here))
  expect_equal(
    latent_lpmf(fns, moved, pars, uppers = uppers, reach = 12L), here,
    tolerance = 1e-10
  )
})
