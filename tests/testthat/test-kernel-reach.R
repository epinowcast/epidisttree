# A line list with one report 80 days after onset, against a maximum delay
# of 5 days. Even with both dates wrong, each within the default Laplace
# reach of 27 days of its true date, the two are at most 58 days apart.
far_report <- function() {
  onset <- as.Date("2025-01-01") + 0:19
  report <- onset + 2
  report[20] <- onset[20] + 80
  return(data.frame(onset = onset, report = report))
}

far_stancode <- function(error, prior = NULL) {
  delays <- epidisttree_delays("onset", "report")
  model_data <- suppressMessages(suppressWarnings(as_epidist_tree_model(
    far_report(), delays,
    max_delay = 5, primary = "uniform",
    obs_date = as.Date("2025-04-15")
  )))
  return(suppressMessages(epidist::epidist(
    model_data,
    family = epidisttree_family(error = error), prior = prior,
    formula = brms::bf(mu ~ 1), fn = brms::make_stancode
  )))
}

test_that("a kernel that cannot reach a far wrong date stops before fitting", {
  expect_error(far_stancode("laplace"), "1 individual")
  expect_error(far_stancode("laplace"), "27 days")
  expect_error(far_stancode("laplace"), "scale")
  expect_error(far_stancode("laplace"), "uniform")
  expect_error(far_stancode("normal"), "errorsd")
})

test_that("a uniform mixture or a wider scale prior can explain it", {
  expect_no_error(far_stancode(c("uniform", "laplace")))
  wide <- brms::prior(
    normal(log(15), 0.5),
    class = "Intercept", dpar = "errorscale"
  )
  expect_no_error(suppressWarnings(far_stancode("laplace", wide)))
  # Rows every recorded date can explain pass with the kernel alone.
  delays <- epidisttree_delays("onset", "report")
  ok <- far_report()
  ok$report[20] <- ok$onset[20] + 3
  model_data <- suppressMessages(as_epidist_tree_model(
    ok, delays,
    max_delay = 5, primary = "uniform", obs_date = as.Date("2025-04-15")
  ))
  expect_no_error(suppressMessages(epidist::epidist(
    model_data,
    family = epidisttree_family(error = "laplace"),
    formula = brms::bf(mu ~ 1), fn = brms::make_stancode
  )))
})

# Two pathways that reach report differently: directly from onset within 5
# days, or through hospital admission, which can come up to 40 days later.
branching_data <- function(onset, report, hosp, pathway) {
  delays <- epidisttree_delays(
    c("onset", "onset", "hosp"), c("report", "hosp", "report"),
    pathway = list("c", "h", "h")
  )
  day <- as.Date("2025-01-01")
  ll <- data.frame(
    onset = day + onset, report = day + report, hosp = day + hosp
  )
  ll$pathway <- pathway
  return(suppressMessages(suppressWarnings(as_epidist_tree_model(
    ll, delays,
    max_delay = c(onsetreport = 5, onsethosp = 5, hospreport = 40),
    pathway = "pathway", primary = "uniform",
    obs_date = as.Date("2025-04-01")
  ))))
}

test_that("an individual is explained when any possible pathway is", {
  # The report 30 days after onset is out of reach of the direct pathway,
  # but the unrecorded admission between them explains it.
  far <- branching_data(
    rep(0, 3), rep(30, 3), rep(NA, 3), list(NA, "c", "h")
  )
  expect_identical(.edt_unreachable(far, 2L), c(FALSE, TRUE, FALSE))
})

test_that("a wrong date on an event with children is checked", {
  # Admission 20 days after onset, against a maximum delay of 5 days, needs
  # the onset or the admission to be wrong by more than a reach of 2 days.
  mid <- branching_data(0, 22, 20, list("h"))
  expect_true(.edt_unreachable(mid, 2L))
  expect_false(.edt_unreachable(mid, 10L))
})

test_that("rows without individuals and uniform mixtures are not checked", {
  delays <- epidisttree_delays("onset", "report")
  model_data <- suppressMessages(suppressWarnings(as_epidist_tree_model(
    far_report(), delays,
    max_delay = 5, primary = "uniform",
    obs_date = as.Date("2025-04-15")
  )))
  attr(model_data, "error") <- "laplace"
  unreachable <- .edt_unreachable(model_data, 27L)
  expect_identical(sum(unreachable), 1L)
  expect_error(.edt_check_kernel_reach(model_data, 27L), "1 individual")
  no_one <- model_data
  no_one$n[unreachable] <- 0
  expect_null(.edt_check_kernel_reach(no_one, 27L))
  attr(model_data, "error") <- c("uniform", "laplace")
  expect_null(.edt_check_kernel_reach(model_data, 27L))
})

test_that("a root window that ends before a row's root rules the row out", {
  delays <- epidisttree_delays("onset", "report")
  day <- as.Date("2025-01-01")
  model_data <- suppressMessages(as_epidist_tree_model(
    data.frame(onset = day + c(0:9, 60), report = day + c(0:9, 60) + 2),
    delays,
    max_delay = 10, primary = "uniform", obs_date = day + 70
  ))
  attr(model_data, "error") <- "laplace"
  expect_false(any(.edt_unreachable(model_data, 5L)))
  expect_null(.edt_check_kernel_reach(model_data, 5L))
  # The window now ends 50 days before the last onset, so both of its dates
  # would be wrong by more than the kernel reaches.
  model_data$edt_win <- model_data$edt_win - 60L
  expect_identical(which(.edt_unreachable(model_data, 5L)), 11L)
  expect_error(.edt_check_kernel_reach(model_data, 5L), "1 individual")
  expect_error(.edt_check_kernel_reach(model_data, 5L), "2025-03-02")
  expect_false(any(.edt_unreachable(model_data, 50L)))
})

test_that("a late row with one date is named with the window's end", {
  delays <- epidisttree_delays("onset", "report")
  day <- as.Date("2025-01-01")
  model_data <- suppressMessages(as_epidist_tree_model(
    data.frame(onset = day + c(0:9, 60), report = day + c(0:9 + 2, NA)),
    delays,
    max_delay = 10, primary = "uniform", obs_date = Inf
  ))
  attr(model_data, "error") <- "laplace"
  expect_identical(which(.edt_unreachable(model_data, 5L)), 11L)
  # Its onset, and the end of the root window.
  expect_error(.edt_check_kernel_reach(model_data, 5L), "2025-03-02")
  expect_error(.edt_check_kernel_reach(model_data, 5L), "2025-01-10")
})
