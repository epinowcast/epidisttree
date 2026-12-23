# Post-processing of short real fits with open rows, with and without a
# covariate derived from the pathway.

for (derived in c(TRUE, FALSE)) {
  label <- if (derived) "with pathway covariates" else "without"

  test_that(paste("date draws of an open fit,", label), quiet_tail({
    of <- open_fit(derived)
    draws <- epidisttree_date_draws(of$fit, ndraws = 5)
    expect_s3_class(draws, "tbl_df")
    expect_setequal(unique(draws$.row), seq_len(nrow(of$data)))
    expect_length(unique(draws$.draw), 5L)
  }))

  test_that(
    paste("delay and probability draws of an open fit,", label),
    quiet_tail({
      of <- open_fit(derived)
      pars <- epidisttree_delay_parameter_draws(of$fit)
      expect_true(all(is.finite(pars$mu)))
      sums <- epidisttree_delay_summary_draws(of$fit)
      expect_true(all(is.finite(sums$mean)))
      probs <- epidisttree_prob_draws(of$fit, ndraws = 5)
      expect_true(all(probs$perror > 0 & probs$perror < 1))
    })
  )

  test_that(paste("loo and pp_check of an open fit,", label), {
    of <- open_fit(derived)
    expect_s3_class(suppressWarnings(loo::loo(of$fit)), "loo")
    expect_s3_class(
      suppressMessages(brms::pp_check(of$fit, ndraws = 5)), "ggplot"
    )
  })

  test_that(
    paste("predictions and pathways of an open fit,", label),
    quiet_tail({
      of <- open_fit(derived)
      # One column per row of the fit with individuals.
      n_ind <- sum(of$fit$data$n > 0)
      yrep <- brms::posterior_predict(of$fit, ndraws = 5)
      expect_identical(dim(yrep), c(5L, n_ind))
      pred <- epidisttree_predicted_draws(of$fit, ndraws = 5)
      expect_setequal(unique(pred$.row), seq_len(n_ind))
      expect_false(anyDuplicated(names(pred)) > 0)
      expect_true(all(pred$pathway %in% attr(of$data, "structure")$pathways))
      pred_new <- epidisttree_predicted_draws(
        of$fit,
        newdata = of$data[1:3, ], ndraws = 5
      )
      expect_setequal(unique(pred_new$.row), 1:3)
      paths <- epidisttree_pathway_draws(of$fit, ndraws = 5)
      expect_true(all(paths$prob >= 0 & paths$prob <= 1))
      # Each row's pathways sum to one in each draw.
      total <- tapply(paths$prob, paste(paths$.row, paths$.draw), sum)
      expect_equal(
        unname(as.numeric(total)), rep(1, length(total)),
        tolerance = 1e-12
      )
      paths_new <- epidisttree_pathway_draws(
        of$fit,
        newdata = of$data[1:3, ], ndraws = 5
      )
      expect_gt(nrow(paths_new), 0)
    })
  )
}

test_that("update() of a fit with rows per pathway drops threads", {
  of <- open_fit(TRUE)
  said <- new.env()
  said$msgs <- character(0)
  refit <- withCallingHandlers(
    suppressWarnings(stats::update(
      of$fit,
      threads = brms::threading(2), chains = 1, iter = 40, warmup = 20,
      refresh = 0, seed = 1
    )),
    message = function(m) {
      said$msgs <- c(said$msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl("without threading", said$msgs, fixed = TRUE)))
  expect_s3_class(refit, "brmsfit")
})

test_that("default strata drop rows no pathway can give", quiet_tail({
  of <- open_fit_site()
  # The site is unknown for one known row, and is still derived from the
  # pathway, so no individual is dropped.
  expect_setequal(.edt_fit_pathway_covariates(of$fit), c("outcome", "site"))
  expect_identical(as.integer(sum(of$fit$data$n)), nrow(of$data))
  strata <- .edt_default_newdata(of$fit)
  seen <- unique(of$fit$data[of$fit$data$n > 0, c("outcome", "site")])
  expect_identical(nrow(strata), nrow(seen))
  key <- function(x) paste(x$outcome, x$site)
  expect_setequal(key(strata), key(seen))
  sums <- epidisttree_delay_summary_draws(of$fit)
  expect_setequal(key(sums), key(seen))
}))

test_that("update() and kfold() of an open fit refit to other rows", {
  of <- open_fit(FALSE)
  rows <- of$fit$data
  refit <- suppressWarnings(suppressMessages(stats::update(
    of$fit,
    newdata = rows[-(1:3), ], refresh = 0
  )))
  expect_identical(brms::standata(refit)$N, nrow(rows) - 3L)
  expect_true(all(is.finite(brms::log_lik(refit))))
  folds <- suppressWarnings(suppressMessages(brms::kfold(of$fit, K = 2)))
  expect_true(all(is.finite(folds$pointwise[, "elpd_kfold"])))
  # The rows left out are predicted worse than when they are fitted.
  loglik <- brms::log_lik(of$fit)
  fitted <- sum(log(colMeans(exp(loglik))))
  expect_lt(folds$estimates["elpd_kfold", "Estimate"], fitted)
})

test_that("reloo() of an open fit refits without a row and predicts it", {
  # One person in each row, as a row is left out whole.
  rows <- open_fit(FALSE)$fit$data
  rows$n <- 1
  fit <- suppressWarnings(suppressMessages(stats::update(
    open_fit(FALSE)$fit,
    newdata = rows, refresh = 0
  )))
  first <- suppressWarnings(loo::loo(fit))
  # Refit for one row only. The fit has too few draws for its own values.
  first$diagnostics$pareto_k[] <- 0
  first$diagnostics$pareto_k[2] <- 1
  again <- suppressWarnings(suppressMessages(brms::reloo(
    fit,
    loo = first
  )))
  before <- first$pointwise[, "elpd_loo"]
  after <- again$pointwise[, "elpd_loo"]
  expect_true(all(is.finite(after)))
  expect_identical(which(after != before), 2L)
})
