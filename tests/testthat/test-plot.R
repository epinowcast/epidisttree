skip_if_not_installed("ggplot2")

mock_delay_draws <- function(n = 20) {
  set.seed(1)
  out <- data.frame(
    .row = 1L, .chain = 1L, .iteration = seq_len(n), .draw = seq_len(n),
    delay = rep(c("onset to report", "onset to hosp"), each = n),
    from = "onset", to = rep(c("report", "hosp"), each = n),
    delay_pathways = rep(c("community, hospital", "hospital"), each = n),
    family = rep(c("lognormal", "gamma"), each = n),
    mu = c(stats::rnorm(n, 1, 0.05), stats::rnorm(n, 4, 0.2)),
    sigma = c(stats::rnorm(n, 0.6, 0.02), rep(NA, n)),
    shape = c(rep(NA, n), stats::rnorm(n, 4, 0.2)),
    stringsAsFactors = FALSE
  )
  return(.edt_new_delay_draws(out))
}

mock_prob_draws <- function(n = 50) {
  set.seed(2)
  return(data.frame(
    .row = 1L, .chain = 1L, .iteration = seq_len(n), .draw = seq_len(n),
    perror = stats::runif(n, 0, 0.1), pmiss = stats::runif(n, 0.1, 0.3)
  ))
}

mock_dates <- function(n = 10) {
  d <- as.Date("2025-01-01")
  recorded <- d + c(0, 2, 1, 30, NA, 5)
  # True dates are fixed, so every draw gives the same summary.
  true <- d + c(0, 2, 1, 4, 3, 5)
  error <- c(FALSE, FALSE, FALSE, TRUE, NA, FALSE)
  key <- data.frame(
    .row = rep(1:3, each = 2), id = rep(1:3, each = 2), pathway = "all",
    event = rep(c("onset", "report"), 3), recorded = recorded,
    date = true, error = error, stringsAsFactors = FALSE
  )
  out <- key[rep(seq_len(nrow(key)), each = n), ]
  out$.draw <- rep(seq_len(n), nrow(key))
  out$.chain <- 1L
  out$.iteration <- out$.draw
  rownames(out) <- NULL
  return(out)
}

test_that("autoplot() draws delay densities per delay", {
  p <- ggplot2::autoplot(mock_delay_draws(), type = "delay")
  expect_s3_class(p, "ggplot")
  built <- ggplot2::ggplot_build(p)
  expect_length(built$data, 2)
  expect_length(unique(built$data[[1]]$PANEL), 2L)
  expect_true(all(built$data[[2]]$y >= 0))
})

test_that("autoplot() overlays the true density per panel", {
  true_values <- data.frame(
    delay = c("onset to report", "onset to hosp"), mean = c(3, 4),
    sd = c(2, 2), stringsAsFactors = FALSE
  )
  p <- ggplot2::autoplot(
    mock_delay_draws(),
    type = "delay", true_values = true_values
  )
  built <- ggplot2::ggplot_build(p)
  truth <- do.call(rbind, lapply(built$data[-(1:2)], function(d) {
    return(d[c("PANEL", "linetype")])
  }))
  expect_true(all(truth$linetype == "dashed"))
  expect_length(unique(truth$PANEL), 2L)
})

test_that("autoplot() errors without delay parameters", {
  expect_error(
    ggplot2::autoplot(
      .edt_new_delay_draws(data.frame(
        delay = "a", family = "lognormal", .draw = 1,
        stringsAsFactors = FALSE
      )),
      type = "delay"
    ),
    "mu"
  )
})

test_that("plots take real draws from several rows of newdata", {
  data <- as_epidist_tree_model(
    toy_linelist(), toy_structure()$delays,
    max_delay = 6L, obs_date = as.Date("2025-01-10"),
    primary = "uniform"
  )
  dp <- toy_dpars(n = 4)
  prep <- mock_prep(data, dp)
  idx <- toy_index(4)
  draws <- .edt_delay_draws(prep, data, idx, rows = 1:2)
  true_values <- data.frame(
    delay = "onset to report", mean = 3, sd = 2, stringsAsFactors = FALSE
  )
  p <- plot(draws, type = "delay", true_values = true_values)
  built <- ggplot2::ggplot_build(p)
  expect_length(unique(built$data[[1]]$PANEL), 3L)
  expect_length(unique(built$data[[1]]$fill), 2L)
  expect_length(unique(built$data[[3]]$PANEL), 1L)
  skip_if_not_installed("ggdist")
  probs <- .edt_prob_draws(prep, data, idx, rows = 1:2)
  pp <- plot_epidisttree_probs(probs, true_values = c(perror = 0.1))
  expect_length(unique(ggplot2::ggplot_build(pp)$data[[1]]$colour), 2L)
})

test_that("plot_epidisttree_probs() shows intervals with optional truth", {
  skip_if_not_installed("ggdist")
  draws <- mock_prob_draws()
  p <- plot_epidisttree_probs(draws)
  expect_s3_class(p, "ggplot")
  built <- ggplot2::ggplot_build(p)
  expect_length(built$data, 1)
  p_truth <- plot_epidisttree_probs(
    draws,
    true_values = c(perror = 0.05, pmiss = 0.2)
  )
  built <- ggplot2::ggplot_build(p_truth)
  expect_length(built$data, 2)
  expect_identical(nrow(built$data[[2]]), 2L)
  expect_identical(unique(built$data[[2]]$shape), 21)
  expect_error(plot_epidisttree_probs(draws[1:4]), "probabilit")
})

test_that("plot_epidisttree_probs() shows error-family parameters", {
  skip_if_not_installed("ggdist")
  draws <- mock_prob_draws()
  draws$errorscale <- stats::runif(nrow(draws), 1, 3)
  draws$errorthetauniform <- stats::runif(nrow(draws), 0.2, 0.4)
  draws$errorthetalaplace <- 1 - draws$errorthetauniform
  p <- plot_epidisttree_probs(draws, true_values = c(errorscale = 2))
  built <- ggplot2::ggplot_build(p)
  # Probabilities and the kernel scale, in days, get their own panels.
  expect_length(unique(built$data[[1]]$PANEL), 2L)
  expect_setequal(
    levels(built$plot$data$.variable),
    c(
      "Error", "Missing", "Mixing weight (uniform)",
      "Mixing weight (laplace)", "Kernel scale"
    )
  )
  expect_identical(nrow(built$data[[2]]), 1L)
})

test_that("plot_epidisttree_dates() marks errors and imputed dates", {
  dates <- mock_dates()
  p <- plot_epidisttree_dates(
    dates,
    ids = 1:3, obs_date = as.Date("2025-01-11")
  )
  expect_s3_class(p, "ggplot")
  built <- ggplot2::ggplot_build(p)
  # Intervals, error arrows, wrong recorded dates, dates and the
  # observation time.
  expect_length(built$data, 5)
  expect_identical(nrow(built$data[[1]]), 2L)
  expect_identical(nrow(built$data[[2]]), 1L)
  expect_identical(nrow(built$data[[4]]), 6L)
})

test_that("plot_epidisttree_dates() draws likely errors larger", {
  p <- plot_epidisttree_dates(
    mock_dates(),
    ids = 1:3, obs_date = as.Date("2025-01-11")
  )
  points <- ggplot2::ggplot_build(p)$data[[4]]
  # Person 2's report is wrong in every draw.
  wrong <- points$shape == .edt_status_shapes()[["Highly likely error"]]
  expect_identical(sum(wrong), 1L)
  # A filled diamond is drawn smaller than a circle of the same size.
  expect_gt(points$size[wrong], max(points$size[!wrong]))
  # It is drawn first, so it does not hide another date on the same day.
  expect_true(wrong[1])
  # One key gives both the shape and the size.
  expect_identical(
    p$scales$get_scales("size")$name, p$scales$get_scales("shape")$name
  )
  expect_named(.edt_status_sizes(), names(.edt_status_shapes()))
})

test_that("plot_epidisttree_dates() shows likely errors by default", {
  p <- plot_epidisttree_dates(mock_dates())
  expect_identical(unique(as.character(p$data$id)), "2")
  clean <- mock_dates()[mock_dates()$.row != 2, ]
  expect_message(plot_epidisttree_dates(clean), "No likely errors")
  p_none <- suppressMessages(plot_epidisttree_dates(clean))
  expect_length(unique(p_none$data$id), 2L)
  p_cap <- plot_epidisttree_dates(mock_dates(), ids = 1:3, n = 2)
  expect_length(unique(p_cap$data$id), 2L)
})

test_that(".edt_status() labels each date", {
  dates <- data.frame(
    recorded = as.Date("2025-01-01") + c(0, 0, 0, 0, NA, NA),
    p_error = c(0.01, 0.3, 0.6, 0.99, NA, NA),
    p_happened = c(1, 1, 1, 1, 0.6, 0.4)
  )
  expect_identical(.edt_status(dates, c(0.05, 0.5, 0.95)), c(
    "Correct", "Possible error", "Likely error", "Highly likely error",
    "Imputed missing", "Not yet happened"
  ))
  expect_identical(.edt_status(dates, c(0.1, 0.2, 0.9))[2], "Likely error")
})

test_that("plot_epidisttree_dates() needs draws", {
  expect_error(
    plot_epidisttree_dates(data.frame(id = 1, median = 1)), "must include"
  )
})

test_that("the date plot gives each date the status of the summary", {
  # Person 2's report is wrong in a tenth, a half, or all of the draws.
  for (wrong in c(0, 1, 5, 10)) {
    draws <- mock_dates()
    at <- draws$id == 2 & draws$event == "report"
    draws$error[at] <- rep(c(TRUE, FALSE), c(wrong, 10 - wrong))
    for (thresholds in list(c(0.05, 0.5, 0.95), c(0.2, 0.6, 0.7))) {
      p <- plot_epidisttree_dates(draws, ids = 1:3, thresholds = thresholds)
      status <- epidisttree_summarise_dates(draws, thresholds = thresholds)
      expect_identical(as.character(p$data$status), status$status)
      expect_setequal(names(.edt_status_shapes()), levels(p$data$status))
      expect_no_error(ggplot2::ggplot_build(p))
      # Only likely errors are moved to their median.
      row <- p$data[p$data$id == "2" & p$data$event == "report", ]
      moved <- row$status %in% c("Likely error", "Highly likely error")
      expect_identical(moved, wrong / 10 >= thresholds[2])
      expect_identical(row$shown, if (moved) row$median else row$recorded)
    }
  }
  expect_error(plot_epidisttree_dates(draws, thresholds = 0.5), "thresholds")
  expect_identical(
    formals(plot_epidisttree_dates)$thresholds,
    formals(epidisttree_summarise_dates)$thresholds
  )
})

test_that("subsetting delay draws keeps their class", {
  draws <- .edt_new_delay_draws(mock_delay_draws())
  expect_s3_class(
    draws[draws$delay == "onset to hosp", ],
    "epidisttree_delay_draws"
  )
})

test_that("autoplot() takes its arguments in the order of epidist", {
  ours <- names(formals(autoplot.epidisttree_delay_draws))
  theirs <- names(formals(
    utils::getFromNamespace("autoplot.epidist_delay_draws", "epidist")
  ))
  expect_identical(ours, theirs[theirs %in% ours])
})

test_that("autoplot() draws each delay in its own panel", {
  draws <- .edt_new_delay_draws(mock_delay_draws())
  p <- ggplot2::autoplot(draws, type = "delay")
  expect_s3_class(p, "ggplot")
  built <- ggplot2::ggplot_build(p)
  expect_length(unique(built$data[[1]]$PANEL), 2L)
  expect_identical(
    levels(p$data$.facet), c(
      "onset to report (community, hospital)",
      "onset to hosp (hospital)"
    )
  )
  expect_s3_class(plot(draws, type = "delay"), "ggplot")
})

test_that("autoplot() plots parameters by delay with true values", {
  draws <- .edt_new_delay_draws(mock_delay_draws())
  true_values <- data.frame(
    delay = c("onset to report", "onset to hosp"), mean = c(3, 4),
    sd = c(2, 2), stringsAsFactors = FALSE
  )
  p <- ggplot2::autoplot(draws, true_values = true_values)
  built <- ggplot2::ggplot_build(p)
  # mu and sigma for the lognormal and mu and shape for the gamma, with
  # the mean and sd of each, all with their true values
  expect_length(unique(built$data[[1]]$PANEL), 8L)
  expect_length(built$data, 2L)
  expect_identical(nrow(built$data[[2]]), 8L)
  expect_length(unique(built$data[[2]]$PANEL), 8L)
  expect_equal(
    p$layers[[2]]$data$value,
    c(log(3) - log(1 + 4 / 9) / 2, sqrt(log(1 + 4 / 9)), 3, 2, 4, 4, 4, 2),
    tolerance = 1e-12
  )
})

test_that("autoplot() keeps only the delays with true values", {
  draws <- .edt_new_delay_draws(mock_delay_draws())
  true_values <- data.frame(
    delay = "onset to hosp", mean = 4, sd = 2, stringsAsFactors = FALSE
  )
  p <- ggplot2::autoplot(draws, type = "delay", true_values = true_values)
  built <- ggplot2::ggplot_build(p)
  dashed <- Filter(function(d) {
    return(all(d$linetype == "dashed"))
  }, built$data)
  expect_length(dashed, 1L)
  expect_length(unique(dashed[[1]]$PANEL), 1L)
})

test_that("delay plots use epidist's style and draw the true density", {
  draws <- .edt_new_delay_draws(mock_delay_draws())
  true_values <- data.frame(
    delay = "onset to hosp", mean = 4, sd = 2, stringsAsFactors = FALSE
  )
  p <- ggplot2::autoplot(draws, type = "delay", true_values = true_values)
  expect_identical(p$theme$legend.position, "bottom")
  expect_identical(
    p$layers[[1]]$aes_params$fill, epidist::epidist_palette()[1]
  )
  truth <- p$layers[[3]]
  expect_identical(truth$aes_params$linetype, "dashed")
  expect_identical(truth$aes_params$colour, "grey30")
  expect_identical(
    as.character(unique(truth$data$.facet)),
    "onset to hosp (hospital)"
  )
  expect_equal(
    truth$data$density,
    stats::dgamma(truth$data$delay, shape = 4, rate = 1),
    tolerance = 1e-8
  )
  # The posterior median density of each delay is evaluated up to the
  # median of its 99th percentile
  ln <- p$data[p$data$.facet == "onset to report (community, hospital)", ]
  d <- mock_delay_draws()[1:20, ]
  expect_equal(
    max(ln$delay),
    stats::median(stats::qlnorm(0.99, d$mu, d$sigma)),
    tolerance = 1e-8
  )
  expect_equal(
    ln$density,
    vapply(ln$delay, function(x) {
      return(stats::median(stats::dlnorm(x, d$mu, d$sigma)))
    }, numeric(1)),
    tolerance = 1e-8
  )
})

test_that("delay plots draw one line per draw and colour strata", {
  draws <- mock_delay_draws()
  two <- draws
  two$.row <- 2L
  draws <- .edt_new_delay_draws(rbind(draws, two))
  p <- ggplot2::autoplot(draws, type = "delay", ndraws = 5)
  expect_identical(p$labels$colour, ".row")
  # 5 draws per row and delay, each on the grid
  expect_identical(nrow(p$data), 2L * 2L * 5L * 101L)
  pp <- ggplot2::autoplot(draws)
  expect_identical(pp$labels$fill, ".row")
  expect_no_error(ggplot2::ggplot_build(pp))
})

test_that("an exponential delay plots only its mean parameter", {
  withr::local_seed(1)
  draws <- .edt_new_delay_draws(data.frame(
    .row = 1L, .draw = 1:20, delay = "a to b", family = "exponential",
    mu = stats::rnorm(20, 3, 0.1), mean = 3, sd = 3,
    stringsAsFactors = FALSE
  ))
  p <- ggplot2::autoplot(draws)
  expect_identical(
    sort(unique(as.character(p$data$parameter))),
    c("mean", "mu", "sd")
  )
  pd <- ggplot2::autoplot(draws, type = "delay")
  expect_no_error(ggplot2::ggplot_build(pd))
})

test_that("autoplot() ignores unused arguments, as epidist does", {
  expect_no_error(ggplot2::autoplot(mock_delay_draws(), colour = "red"))
})

test_that("autoplot() warns when it cannot draw a true delay", {
  skip_if_not_installed("flexsurv")
  withr::local_seed(1)
  draws <- .edt_new_delay_draws(data.frame(
    .row = 1L, .draw = 1:20, delay = "a to b", family = "gengamma",
    mu = stats::rnorm(20, 1, 0.05), sigma = 0.5, Q = 0.5,
    stringsAsFactors = FALSE
  ))
  true_values <- data.frame(
    delay = "a to b", mean = 3, sd = 2, stringsAsFactors = FALSE
  )
  expect_warning(
    ggplot2::autoplot(draws, type = "delay", true_values = true_values),
    "gengamma"
  )
})

test_that("the plot style is epidist's, with no local copies", {
  ns <- asNamespace("epidisttree")
  for (f in c(
    ".edt_epidist_style", ".edt_plot_theme", ".edt_palette", ".edt_colour_scale"
  )) {
    expect_false(exists(f, envir = ns, inherits = FALSE), label = f)
  }
})

test_that("plot() matches true values to delays on different pathways", {
  draws <- mock_delay_draws()
  # The same events on two pathways, each with its own delay.
  draws$delay <- "onset to death"
  draws$to <- "death"
  draws$delay_pathways <- rep(c("home", "ward"), each = 20)
  truth <- data.frame(
    delay = "onset to death", delay_pathways = c("home", "ward"),
    mean = c(3, 9), sd = c(2, 4), stringsAsFactors = FALSE
  )
  true_means <- function(true_values) {
    p <- plot(draws, true_values = true_values)
    drawn <- p$layers[[length(p$layers)]]$data
    drawn <- drawn[drawn$parameter == "mean", ]
    return(stats::setNames(drawn$value, as.character(drawn$.facet)))
  }
  expected <- c("onset to death (home)" = 3, "onset to death (ward)" = 9)
  expect_identical(true_means(truth), expected)
  expect_identical(true_means(truth[2:1, ]), expected)
  # Truth for one pathway is not drawn on the other.
  expect_identical(true_means(truth[2, ]), expected[2])
  # Truth without pathways applies to every delay with its label.
  shared <- true_means(truth[1, c("delay", "mean", "sd")])
  expect_identical(unname(shared), c(3, 3))
  # A delay that is alone between its events needs no match on pathways, so
  # a fit can leave out the pathways of the simulation.
  draws <- draws[draws$delay_pathways == "home", ]
  draws$delay_pathways <- "all"
  expect_identical(unname(true_means(truth[1, ])), 3)
})

test_that("plot_epidisttree_probs() takes true values as a data frame", {
  skip_if_not_installed("ggdist")
  points <- function(draws, truth) {
    p <- plot_epidisttree_probs(draws, true_values = truth)
    d <- p$layers[[length(p$layers)]]$data
    d <- d[order(as.character(d$.variable), d$.value), ]
    return(stats::setNames(d$.value, as.character(d$.variable)))
  }
  shared <- mock_prob_draws()
  shared <- rbind(
    cbind(shared, event = "onset"), cbind(shared, event = "report")
  )
  truth <- data.frame(
    event = c("onset", "report"), perror = 0.05, pmiss = c(0.1, 0.3),
    errorscale = 2, stringsAsFactors = FALSE
  )
  # Draws with one probability for every event show each event's truth on it,
  # and a parameter that is not in the draws is left out.
  expect_identical(
    points(shared, truth),
    stats::setNames(c(0.05, 0.1, 0.3), c("Error", "Missing", "Missing"))
  )
  by_event <- shared
  later <- by_event$event == "report"
  by_event$pmiss[later] <- by_event$pmiss[later] + 0.1
  by_event$perror[later] <- by_event$perror[later] + 0.1
  expect_identical(
    points(by_event, truth[2:1, ]),
    c(
      "Error (onset)" = 0.05, "Error (report)" = 0.05,
      "Missing (onset)" = 0.1, "Missing (report)" = 0.3
    )
  )
  expect_error(plot_epidisttree_probs(shared, truth["pmiss"]), "event")
})

test_that("plots draw the true values of each covariate in the draws", {
  draws <- data.frame(
    .draw = 1:20, .row = rep(1:2, each = 20),
    age = rep(c("old", "young"), each = 20),
    delay = "onset to report", family = "lognormal",
    mu = 1 + 1:20 / 100, sigma = 0.5, stringsAsFactors = FALSE
  )
  draws <- epidist::add_summaries(draws, family = brms::lognormal())
  class(draws) <- c("epidisttree_delay_draws", "data.frame")
  true_values <- data.frame(
    age = c("old", "young", "child"), delay = "onset to report",
    mean = c(3, 5, 9), sd = c(2, 3, 4), stringsAsFactors = FALSE
  )
  true_means <- function(draws) {
    p <- plot(draws, true_values = true_values)
    layer <- Filter(function(l) inherits(l$geom, "GeomVline"), p$layers)[[1]]
    return(layer$data$value[layer$data$parameter == "mean"])
  }
  expect_equal(true_means(draws), c(3, 5), tolerance = 1e-8)
  expect_equal(true_means(draws[draws$age == "young", ]), 5, tolerance = 1e-8)
  p <- plot(draws, type = "delay", true_values = true_values)
  expect_length(unique(ggplot2::layer_data(p, length(p$layers))$group), 2)
  expect_no_error(ggplot2::ggplot_build(p))

  probs <- data.frame(
    .draw = 1:20, .row = 1, age = "young", event = rep(c("a", "b"), each = 20),
    perror = 0.1, pmiss = rep(c(0.2, 0.3), each = 20) + 1:20 / 1000,
    stringsAsFactors = FALSE
  )
  truth <- data.frame(
    age = rep(c("old", "young"), 2), event = rep(c("a", "b"), each = 2),
    perror = 0.1, pmiss = c(0.9, 0.2, 0.8, 0.3), stringsAsFactors = FALSE
  )
  p <- plot_epidisttree_probs(probs, true_values = truth)
  points <- p$layers[[length(p$layers)]]$data
  expect_setequal(points$.value, c(0.1, 0.2, 0.3))
})
