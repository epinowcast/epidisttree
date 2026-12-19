test_that("log_lik with pathway covariates in any term matches Stan", {
  skip_on_cran()
  skip_if_no_cmdstan()
  data <- open_sim(40, 5)
  expect_true(attr(data, "edt_open"))
  formulas <- list(
    smooth = brms::bf(mu ~ s(age, by = outcome, k = 3), ppathdead ~ 1),
    group = brms::bf(mu ~ (1 | outcome), pmisshosp ~ outcome),
    interaction = brms::bf(mu ~ age * outcome, perrordeath ~ pathway),
    gp = brms::bf(mu ~ gp(age, by = outcome, k = 5, c = 5 / 4)),
    slope = brms::bf(mu ~ (age | outcome)),
    crossed = brms::bf(mu ~ (1 | grp:outcome), ppathdead ~ 1),
    delay_group = brms::bf(mu ~ outcome + (1 | grp), sigma ~ (1 | outcome)),
    monotonic = brms::bf(mu ~ mo(as.ordered(grp)) * outcome)
  )
  for (term in names(formulas)) {
    res <- loglik_and_lpmf(data, formulas[[term]])
    # Each individual has a row for each pathway.
    expect_identical(nrow(res$tdata), 2L * sum(res$tdata$n > 0), label = term)
    expect_equal(res$ll, res$lp, tolerance = 1e-8, label = term)
  }
})

test_that("rows per pathway fit without threading, with a message", {
  data <- covariate_data()
  thr <- brms::threading(2)
  fam <- epidist::epidist_family(data, family = brms::lognormal())
  args_for <- function(formula) {
    form <- epidist::epidist_formula(data, fam, formula)
    tdata <- transform_with(data, formula)
    return(epidist::epidist_fit_args(
      tdata, list(threads = thr, init = 0),
      family = fam, formula = form
    ))
  }
  expect_message(args_for(brms::bf(mu ~ outcome)), "without threading")
  args <- suppressMessages(args_for(brms::bf(mu ~ outcome)))
  expect_null(args$threads)
  expect_identical(args$init, 0)
  # Without rows per pathway threading is kept.
  expect_identical(args_for(brms::bf(mu ~ 1))$threads, thr)
})

test_that("predicted draws of an open row sample each draw's pathway", {
  data <- open_prep_data()
  ndraws <- 400
  idx <- data.frame(
    .chain = 1L, .iteration = seq_len(ndraws), .draw = seq_len(ndraws)
  )
  draws_with <- function(ppath) {
    prep <- mock_prep(data, open_dpars(data, ndraws, rep(ppath, ndraws)))
    withr::local_seed(3)
    out <- .edt_predicted_draws(prep, data, idx)
    return(out[out$.row == 3, ])
  }
  dead <- draws_with(20)
  alive <- draws_with(-20)
  # Each replicate takes one pathway, and has every event of the possible
  # pathways, with no date for events not on its pathway.
  expect_setequal(dead$event, c("onset", "hosp", "death", "discharge"))
  expect_true(all(dead$pathway == "dead"))
  expect_true(all(alive$pathway == "alive"))
  expect_true(all(is.na(dead$.prediction[dead$event == "discharge"])))
  expect_true(all(is.na(alive$.prediction[alive$event == "death"])))
  # Even odds give both pathways.
  even <- draws_with(0)
  expect_setequal(unique(even$pathway), c("alive", "dead"))
  per_draw <- tapply(even$pathway, even$.draw, function(x) length(unique(x)))
  expect_true(all(per_draw == 1L))
})

test_that("rows per pathway are not read as days of the root curve", {
  ll <- open_linelist()
  ll$pathway <- list("dead", "alive", c("alive", "dead"), c("alive", "dead"))
  ll$outcome <- c("died", "lived", NA, NA)
  data <- as_epidist_tree_model(
    ll, open_delays(),
    pathway = "pathway", obs_date = as.Date("2025-01-25"),
    max_delay = 12, primary = "curve"
  )
  sd <- suppressMessages(epidist::epidist(
    data,
    formula = brms::bf(mu ~ outcome, lroot ~ s(root_day, k = 3)),
    fn = brms::make_standata
  ))
  expect_length(sd$edt_grid, sd$edt_W)
  # The grid rows are the days of the root window, in order.
  tdata <- transform_with(
    data, brms::bf(mu ~ outcome, lroot ~ s(root_day, k = 3))
  )
  expect_true(all(tdata$n[sd$edt_grid] == 0 & tdata$edt_unit[sd$edt_grid] == 0))
})
